#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0

# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///

"""Combine the mouse ENCODE ChromHMM tracks and build the demo metadata."""

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
import urllib.request
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
GENES = {
    "Ascl1": "ENSMUSG00000020052",
    "Gata4": "ENSMUSG00000021944",
    "Hopx": "ENSMUSG00000059325",
}
STATES = set(
    (
        "Pr-A Pr-W Pr-B Pr-F En-Sd En-Sp En-W En-Pd En-Pp Tr-S Tr-P Tr-I Hc-P Hc-H NS"
    ).split()
)
STRONG_ENHANCERS = {"En-Sd", "En-Sp"}
TISSUES = {"Facial": "Facial prominence", "Neural": "Neural tube"}


def fingerprint(path: Path) -> dict[str, int | str]:
    with path.open("rb") as stream:
        return {
            "fileSizeBytes": path.stat().st_size,
            "sha256": hashlib.file_digest(stream, "sha256").hexdigest(),
        }


def fetch(source: dict[str, Any]) -> Path:
    path = ROOT / "download" / source["path"]
    expected = {key: source[key] for key in ("fileSizeBytes", "sha256")}
    if path.is_file():
        if fingerprint(path) != expected:
            raise ValueError(f"Cached input does not match provenance: {path}")
        return path

    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
    try:
        with (
            urllib.request.urlopen(source["url"], timeout=90) as response,
            temporary.open("wb") as stream,
        ):
            shutil.copyfileobj(response, stream)
        if fingerprint(temporary) != expected:
            raise ValueError(f"Downloaded input does not match provenance: {path}")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def sample_fields(path: Path) -> tuple[str, str, str]:
    sample = path.stem.removeprefix("encode3RenChromHmm")
    match = re.fullmatch(r"([A-Za-z]+)(E1[1-6]|P0)", sample)
    if match is None:
        raise ValueError(f"Unexpected sample name: {path.name}")
    tissue, age = match.groups()
    return (
        sample,
        TISSUES.get(tissue, tissue),
        f"{age}.5" if age.startswith("E") else age,
    )


def load_expression(
    files: list[dict[str, Any]],
) -> dict[tuple[str, str], dict[str, float]]:
    symbols = {gene_id: symbol for symbol, gene_id in GENES.items() if symbol != "Hopx"}
    grouped: dict[tuple[str, str], list[dict[str, Decimal]]] = defaultdict(list)
    for file in files:
        with fetch(file).open(newline="") as stream:
            values = {
                symbols[gene_id]: Decimal(row["TPM"])
                for row in csv.DictReader(stream, delimiter="\t")
                if (gene_id := row["gene_id"].partition(".")[0]) in symbols
            }
        if set(values) != set(symbols.values()):
            raise ValueError(f"Missing bookmark gene in {file['path']}")
        grouped[file["tissue"], file["stageLabel"]].append(values)

    means = {}
    for condition, replicates in grouped.items():
        if len(replicates) != 2:
            raise ValueError(f"Expected two biological replicates for {condition}")
        means[condition] = {
            symbol: float(sum(values[symbol] for values in replicates) / 2)
            for symbol in symbols.values()
        }
    return means


def read_bookmark_genes(annotations: Path) -> dict[str, tuple[str, int, int, str]]:
    genes = {}
    with annotations.open(newline="") as source:
        for row in csv.DictReader(source, delimiter="\t"):
            if (symbol := row["symbol"]) in GENES:
                start = int(row["start"])
                genes[symbol] = (
                    row["chrom"],
                    start,
                    start + int(row["length"]),
                    row["strand"],
                )
    if set(genes) != set(GENES):
        raise ValueError("GENCODE is missing a bookmark gene")
    return genes


def merge_segments(
    paths: list[Path],
    sizes: dict[str, int],
    expression: dict[tuple[str, str], dict[str, float]],
    scratch: Path,
    tools: dict[str, str],
) -> tuple[int, dict[str, str]]:
    unpacked = scratch / "track.bed"
    colors: dict[str, str] = {}
    total_count = 0
    with (
        (scratch / "segments.bed").open("w") as segments,
        (scratch / "samples.tsv").open("w", newline="") as metadata,
        (scratch / "state-coverage.tsv").open("w", newline="") as histogram,
    ):
        writer = csv.writer(metadata, delimiter="\t", lineterminator="\n")
        histogram_writer = csv.writer(histogram, delimiter="\t", lineterminator="\n")
        histogram_writer.writerow(("sample", "state", "coveredBases"))
        writer.writerow(
            (
                "sample",
                "displayName",
                "tissue",
                "stage",
                "strongEnhancerPercent",
                "polycombPercent",
                "gata4Tpm",
                "ascl1Tpm",
            )
        )
        for index, path in enumerate(paths, 1):
            sample, tissue, stage = sample_fields(path)
            subprocess.run([tools["bigBedToBed"], path, unpacked], check=True)
            covered: Counter[str] = Counter()
            previous_end: dict[str, int] = defaultdict(int)
            with unpacked.open() as source:
                for line in source:
                    chrom, start, end, state, _, _, _, _, rgb = line.rstrip("\n").split(
                        "\t"
                    )
                    first, last = int(start), int(end)
                    if (
                        not previous_end[chrom] <= first < last <= sizes[chrom]
                        or state not in STATES
                    ):
                        raise ValueError(
                            f"Invalid segment in {path.name}: {line.rstrip()}"
                        )
                    if colors.setdefault(state, rgb) != rgb:
                        raise ValueError(f"Inconsistent UCSC color for {state}")
                    previous_end[chrom] = last
                    covered[state] += last - first
                    segments.write(f"{chrom}\t{start}\t{end}\t{state}\t{sample}\n")
                    total_count += 1
            histogram_writer.writerows(
                (sample, state, covered[state]) for state in sorted(STATES)
            )
            bases = covered.total()
            enhancer_bases = sum(covered[state] for state in STRONG_ENHANCERS)
            tpm = expression.get((tissue, stage), {})
            writer.writerow(
                (
                    sample,
                    f"{tissue} {stage}",
                    tissue,
                    stage,
                    f"{100 * enhancer_bases / bases:.6f}",
                    f"{100 * covered['Hc-P'] / bases:.6f}",
                    tpm.get("Gata4"),
                    tpm.get("Ascl1"),
                )
            )
            if index % 12 == 0 or index == len(paths):
                print(f"Decoded {index}/{len(paths)} tracks", flush=True)
    return total_count, colors


def query(
    tool: str, bigbed: Path, chrom: str, start: int, end: int
) -> dict[str, Counter[str]]:
    result = subprocess.run(
        [tool, f"-chrom={chrom}", f"-start={start}", f"-end={end}", bigbed, "stdout"],
        check=True,
        text=True,
        stdout=subprocess.PIPE,
    )
    bases: dict[str, Counter[str]] = defaultdict(Counter)
    for row in result.stdout.splitlines():
        _, first, last, state, sample = row.split("\t")
        bases[sample][state] += min(end, int(last)) - max(start, int(first))
    return bases


def validate_bookmarks(
    tool: str, bigbed: Path, genes: dict[str, tuple[str, int, int, str]]
) -> dict[str, Any]:
    results = {}
    for gene, region, samples, expected, expected_tss in (
        (
            "Gata4",
            ("chr14", 63181234, 63288624),
            ("HeartE12", "ForebrainE12", "LimbE12"),
            {"HeartE12": 32000},
            ("Pr-A", "Hc-P", "Hc-P"),
        ),
        (
            "Ascl1",
            ("chr10", 87301848, 87515210),
            ("ForebrainE12", "HeartE12", "LimbE12"),
            {"ForebrainE12": 14600},
            ("Pr-A", "Pr-B", "Pr-B"),
        ),
        (
            "Hopx",
            ("chr5", 77084370, 77116768),
            ("LungE14", "LungE15", "LungE16", "LungP0"),
            {"LungE14": 0, "LungE15": 800, "LungE16": 1400, "LungP0": 2800},
            (),
        ),
    ):
        bases = query(tool, bigbed, *region)
        enhancers = {
            sample: sum(bases[sample][state] for state in STRONG_ENHANCERS)
            for sample in samples
        }
        if any(enhancers[sample] != value for sample, value in expected.items()):
            raise ValueError(
                f"Strong-enhancer coverage differs from the paper for {gene}: "
                f"{enhancers}"
            )

        result: dict[str, Any] = {"strongEnhancerBases": enhancers}
        if expected_tss:
            chrom, start, end, strand = genes[gene]
            tss = end - 1 if strand == "-" else start
            states = query(tool, bigbed, chrom, tss, tss + 1)
            tss_states = {sample: next(iter(states[sample])) for sample in samples}
            if tuple(tss_states.values()) != expected_tss:
                raise ValueError(
                    f"TSS states differ from the paper for {gene}: {tss_states}"
                )
            result["gencodeTssState"] = tss_states
        results[gene] = result
    return results


def verify_artifacts(
    directory: Path, artifacts: dict[str, dict[str, int | str]]
) -> None:
    for relative, expected in artifacts.items():
        path = directory / Path(relative).name
        if fingerprint(path) != expected:
            raise ValueError(f"Artifact does not match the accepted build: {path}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ucsc-bin-dir", type=Path, help="Directory with the UCSC Kent tools"
    )
    parser.add_argument(
        "--verify-only", action="store_true", help="Verify existing output hashes"
    )
    args = parser.parse_args()

    provenance = json.loads((ROOT / "provenance.json").read_text())
    sources = {source["id"]: source for source in provenance["sources"]}
    artifacts = provenance["distribution"]["artifacts"]
    if args.verify_only:
        if not artifacts:
            raise ValueError("No accepted artifact fingerprints are recorded")
        verify_artifacts(ROOT / "output", artifacts)
        print(f"Verified {len(artifacts)} artifacts")
        return

    tools = {}
    for name in ("bigBedToBed", "bedToBigBed"):
        command = str(args.ucsc_bin_dir.resolve() / name) if args.ucsc_bin_dir else name
        executable = shutil.which(command)
        if executable is None:
            parser.error(f"{name} is required. Set --ucsc-bin-dir or put it on PATH.")
        tools[name] = executable

    for name in ("download", "work", "output"):
        (ROOT / name).mkdir(exist_ok=True)
    tracks = [fetch(file) for file in sources["mouse-chromhmm"]["files"]]
    sample_ids = [sample_fields(path)[0] for path in tracks]
    if len(sample_ids) != 66 or len(set(sample_ids)) != len(sample_ids):
        raise ValueError("Expected 66 different mouse ChromHMM tracks")
    chrom_sizes = fetch(sources["mm10"])
    sizes = {
        chrom: int(size)
        for chrom, size in (
            line.split() for line in chrom_sizes.read_text().splitlines()
        )
    }
    expression = load_expression(sources["encode-rna"]["files"])
    if len(expression) != 12 or not set(expression) <= {
        sample_fields(path)[1:] for path in tracks
    }:
        raise ValueError("Expected 12 RNA conditions matched to the ChromHMM tracks")
    annotations = fetch(sources["mcca-gencode-m25"])
    genes = read_bookmark_genes(annotations)

    with tempfile.TemporaryDirectory(dir=ROOT / "work") as directory:
        scratch = Path(directory)
        shutil.copyfile(annotations, scratch / annotations.name)
        record_count, colors = merge_segments(tracks, sizes, expression, scratch, tools)
        if set(colors) != STATES:
            raise ValueError(
                "The combined data does not contain all 15 ChromHMM states"
            )

        sorted_bed = scratch / "segments.sorted.bed"
        print("Sorting the combined BED", flush=True)
        subprocess.run(
            [
                "sort",
                "-T",
                scratch,
                "-S",
                "128M",
                "-k1,1",
                "-k2,2n",
                "-k3,3n",
                "-k5,5",
                "-k4,4",
                "-o",
                sorted_bed,
                scratch / "segments.bed",
            ],
            env={**os.environ, "LC_ALL": "C"},
            check=True,
        )
        bigbed = scratch / "chromatin-states.bb"
        print("Writing the indexed BigBed", flush=True)
        subprocess.run(
            [
                tools["bedToBigBed"],
                "-type=bed4+1",
                f"-as={ROOT / 'scripts/segments.as'}",
                sorted_bed,
                chrom_sizes,
                bigbed,
            ],
            check=True,
        )
        bookmarks = validate_bookmarks(tools["bigBedToBed"], bigbed, genes)

        names = (
            "chromatin-states.bb",
            "samples.tsv",
            annotations.name,
            "state-coverage.tsv",
        )
        report = {
            "recordCount": record_count,
            "stateColors": colors,
            "bookmarks": bookmarks,
            "artifacts": {
                f"output/{name}": fingerprint(scratch / name) for name in names
            },
        }
        if artifacts:
            verify_artifacts(scratch, artifacts)
        for name in names:
            (scratch / name).replace(ROOT / "output" / name)
        (ROOT / "work" / "prepare-report.json").write_text(
            json.dumps(report, indent=2) + "\n"
        )
        print(f"Prepared {record_count:,} segments in {len(tracks)} tracks")


if __name__ == "__main__":
    main()
