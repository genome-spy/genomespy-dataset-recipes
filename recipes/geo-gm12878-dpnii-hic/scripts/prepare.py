#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
#
# Build the hg19 GM12878 DpnII contact map for the Hi-C example. Verify the
# pinned GEO input and Juicer Tools, then extract raw 5 kb intrachromosomal
# contacts. Rebuild the nine base-pair resolutions and recompute VC, VC_SQRT,
# and KR. Check the matrix structure, SELL contacts, and output fingerprint
# before placing the finished .hic file in output/.

# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///

"""Rebuild the GEO GM12878 DpnII matrix with cis contacts and BP bins."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import struct
import subprocess
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Any, BinaryIO

ROOT = Path(__file__).resolve().parents[1]
BASE_RESOLUTION = 5000
SELL_START, SELL_END = 169540000, 169740000
SELL_ANCHORS = (169570000, 169675000)
NORMALIZATIONS = ("VC", "VC_SQRT", "KR")


@dataclass
class Header:
    genome: str
    chromosomes: dict[str, int]
    bp: tuple[int, ...]
    frag: tuple[int, ...]
    pairs: set[tuple[str, str]]


def read_int(file: BinaryIO, fmt: str = "<i") -> int:
    return int(struct.unpack(fmt, file.read(struct.calcsize(fmt)))[0])


def read_string(file: BinaryIO) -> str:
    value = bytearray()
    while chunk := file.read(1):
        if chunk == b"\0":
            return value.decode("utf-8")
        value.extend(chunk)
    raise ValueError("Truncated .hic string")


def read_header(path: Path) -> Header:
    """Read just the header and chromosome-pair index of a v8 or v9 file."""
    with path.open("rb") as file:
        if file.read(4) != b"HIC\0":
            raise ValueError(f"{path.name} is not a .hic file")
        version = read_int(file)
        if version not in (8, 9):
            raise ValueError(f"Unsupported .hic version {version}")
        large = version == 9
        footer = read_int(file, "<q")
        genome = read_string(file)
        if large:
            # v9 adds the normalization index offset and length here.
            file.seek(16, os.SEEK_CUR)
        for _ in range(read_int(file)):
            read_string(file)
            read_string(file)
        chromosomes = {}
        for _ in range(read_int(file)):
            name = read_string(file)
            # Juicer capitalizes the pseudo-chromosome differently in v8 and v9.
            chromosomes["All" if name.lower() == "all" else name] = read_int(
                file, "<q" if large else "<i"
            )
        bp = tuple(read_int(file) for _ in range(read_int(file)))
        frag = tuple(read_int(file) for _ in range(read_int(file)))
        names = list(chromosomes)
        # Skip the footer's byte count to reach the chromosome-pair index.
        file.seek(footer + (8 if large else 4))
        pairs = set()
        for _ in range(read_int(file)):
            left, right = map(int, read_string(file).split("_"))
            pairs.add((names[left], names[right]))
            file.seek(12, os.SEEK_CUR)
    return Header(genome, chromosomes, bp, frag, pairs)


def sha256(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def verify_download(path: Path, record: dict[str, Any]) -> None:
    if path.stat().st_size != record["fileSizeBytes"]:
        raise ValueError(f"{path.name} has an unexpected byte size")
    if "sha256" in record and sha256(path) != record["sha256"]:
        raise ValueError(f"{path.name} has an unexpected SHA-256")
    with path.open("rb") as file:
        for fingerprint in record.get("sha256Ranges", []):
            file.seek(fingerprint["offset"])
            digest = hashlib.sha256(file.read(fingerprint["bytes"])).hexdigest()
            if digest != fingerprint["sha256"]:
                raise ValueError(
                    f"{path.name} differs at offset {fingerprint['offset']}"
                )


def download(record: dict[str, Any]) -> Path:
    path = ROOT / "download" / record["filename"]
    if path.exists():
        verify_download(path, record)
        return path

    # Resume interrupted downloads and rename only after verification.
    partial = path.with_suffix(path.suffix + ".part")
    if not partial.exists() or partial.stat().st_size != record["fileSizeBytes"]:
        subprocess.run(
            [
                "curl",
                "--fail",
                "--location",
                "--retry",
                "2",
                "--continue-at",
                "-",
                "--output",
                str(partial),
                record["url"],
            ],
            check=True,
        )
    verify_download(partial, record)
    partial.replace(path)
    return path


def run_juicer(command: list[str], *args: str | Path) -> None:
    subprocess.run([*command, *(str(arg) for arg in args)], check=True)


def rebuild(command: list[str], source: Path, header: Header, work: Path) -> Path:
    pairs = work / "cis-contacts.txt.gz"
    dump = work / "chromosome.tsv"
    # Reuse one dump file to keep only one chromosome's plain text on disk.
    # With Juicer's nine-column scored format, each pixel is written once with
    # its observed count. Different dummy fragment IDs preserve diagonal pixels.
    with gzip.open(pairs, "wt", encoding="ascii", compresslevel=1) as scored:
        for chrom in header.chromosomes:
            if chrom.lower() == "all" or (chrom, chrom) not in header.pairs:
                continue
            dump.unlink(missing_ok=True)
            run_juicer(
                command,
                "dump",
                "observed",
                "NONE",
                source,
                chrom,
                chrom,
                "BP",
                str(BASE_RESOLUTION),
                dump,
            )
            with dump.open(encoding="ascii") as pixels:
                for line in pixels:
                    x, y, count = line.split()
                    scored.write(f"0\t{chrom}\t{x}\t0\t1\t{chrom}\t{y}\t1\t{count}\n")

    # Juicer aggregates the 5 kb counts into coarser bins and rebuilds the overview.
    rebuilt = work / "gm12878-dpnii-cis.hic"
    levels = ",".join(map(str, header.bp))
    run_juicer(
        command, "pre", "-n", "-d", "-r", levels, "-t", work, pairs, rebuilt, "hg19"
    )
    run_juicer(command, "addNorm", "-j", "1", "-k", ",".join(NORMALIZATIONS), rebuilt)
    return rebuilt


def dump_sell(
    command: list[str], path: Path, level: int, output: Path
) -> dict[tuple[int, int], float]:
    # Read the full chr1 dump and filter locally to use the same check for v8 and v9.
    output.unlink(missing_ok=True)
    run_juicer(
        command,
        "dump",
        "observed",
        "NONE",
        path,
        "1",
        "1",
        "BP",
        str(level),
        output,
    )
    pixels = {}
    with output.open(encoding="ascii") as file:
        for line in file:
            x_start, y_start, count = line.split()
            x, y = int(x_start), int(y_start)
            if SELL_START <= x < SELL_END and SELL_START <= y < SELL_END:
                pixels[x, y] = float(count)
    return pixels


def verify_output(
    command: list[str], source: Path, result: Path, work: Path
) -> dict[str, Any]:
    original, stripped = read_header(source), read_header(result)
    # The pseudo-chromosome describes the overview, whose length can change.
    stripped.chromosomes.pop("All", None)
    original.chromosomes.pop("All", None)
    if (
        stripped.genome != original.genome
        or stripped.chromosomes != original.chromosomes
    ):
        raise ValueError(
            "The rebuilt file changed the genome assembly or chromosome sizes"
        )
    if set(stripped.bp) != set(original.bp) or stripped.frag:
        raise ValueError("The rebuilt file has unexpected resolutions")
    if stripped.pairs != {(a, b) for a, b in original.pairs if a == b}:
        raise ValueError("The rebuilt file has unexpected chromosome pairs")

    counts = {}
    dump = work / "verify.tsv"
    for level in (5000, 10000, 25000):
        before = dump_sell(command, source, level, dump)
        after = dump_sell(command, result, level, dump)
        if not before or before != after:
            raise ValueError(f"Observed counts changed at the SELL locus at {level} bp")
        counts[level] = len(after)

    # Both bins of the example contact need usable balancing weights.
    for normalization in NORMALIZATIONS:
        for level in (5000, 10000):
            anchor_bins = {pos // level for pos in SELL_ANCHORS}
            dump.unlink(missing_ok=True)
            run_juicer(
                command,
                "dump",
                "norm",
                normalization,
                result,
                "1",
                "BP",
                str(level),
                dump,
            )
            with dump.open(encoding="ascii") as file:
                weights = [
                    float(line) for i, line in enumerate(file) if i in anchor_bins
                ]
            if len(weights) != len(anchor_bins) or not all(
                math.isfinite(value) and value > 0 for value in weights
            ):
                raise ValueError(f"Missing {normalization} at SELL at {level} bp")

    return {
        "cisChromosomeCount": len(stripped.pairs - {("All", "All")}),
        "basePairResolutions": sorted(stripped.bp),
        "sellNonzeroPixelCounts": counts,
        "checkedNormalizations": list(NORMALIZATIONS),
    }


def main() -> None:
    java_home = os.environ.get("JAVA_HOME")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--java", default=str(Path(java_home) / "bin/java") if java_home else "java"
    )
    args = parser.parse_args()
    subprocess.run([args.java, "-version"], check=True)

    record = json.loads((ROOT / "provenance.json").read_text(encoding="utf-8"))
    for name in ("download", "work", "output"):
        (ROOT / name).mkdir(exist_ok=True)
    jar = download(record["tools"]["juicerTools"])
    source = download(record["sources"][0])
    header = read_header(source)
    if (
        header.genome != "hg19"
        or sorted(header.bp) != record["parameters"]["basePairResolutions"]
    ):
        raise ValueError("Unexpected assembly or base-pair resolutions in the GEO file")

    command = [args.java, "-Xmx4g", "-jar", str(jar)]
    output = ROOT / record["outputs"]["matrix"]["path"]
    # Stage the build under work/ so a failed check leaves the previous output intact.
    with TemporaryDirectory(dir=ROOT / "work") as tmp:
        work = Path(tmp)
        result = rebuild(command, source, header, work)
        validation = verify_output(command, source, result, work)
        fingerprint = {"fileSizeBytes": result.stat().st_size, "sha256": sha256(result)}
        if expected := record["outputs"]["matrix"].get("sha256"):
            if fingerprint["sha256"] != expected:
                raise ValueError(
                    "The rebuilt output differs from the accepted fingerprint"
                )
        source_sha = sha256(source)
        result.replace(output)
        report = {
            "sourceSha256": source_sha,
            "output": fingerprint,
            "validation": validation,
        }
        (ROOT / "work" / "verification.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8"
        )
    print(f"Wrote {output} ({fingerprint['fileSizeBytes']:,} bytes)")


if __name__ == "__main__":
    main()
