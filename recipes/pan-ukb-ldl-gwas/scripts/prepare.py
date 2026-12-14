#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = ["numpy==2.4.6", "pyarrow==24.0.0", "pysam==0.24.0"]
# ///

"""Build GRCh37 LDL association tracks and indexed reference genotypes for LD."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import shutil
import subprocess
import tarfile
from collections import defaultdict
from collections.abc import Iterator
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path
from typing import BinaryIO

import numpy as np  # type: ignore[import-not-found]
import pyarrow as pa  # type: ignore[import-not-found]
import pysam  # type: ignore[import-not-found]

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
WORK = ROOT / "work"
META = json.loads((ROOT / "provenance.json").read_text(encoding="utf-8"))
ARTIFACTS = META["distribution"]["artifacts"]
CHROMS = range(1, 23)
LEVELS = [524288, 131072, 32768, 8192, 2048, 512, 128]
SAMPLES = 489


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inputs(current_pubmed: bool) -> dict[str, Path]:
    """Reuse verified inputs and never treat a partial download as complete."""
    paths = {}
    for item in META["sources"]:
        live = current_pubmed and item["id"] == "pubmed"
        path = (WORK if live else ROOT / "download") / item["file"]
        path.parent.mkdir(exist_ok=True)
        candidate = path
        if live or not path.exists():
            print(f"Downloading {path.name}", flush=True)
            candidate = path.with_suffix(path.suffix + ".part")
            subprocess.run(
                ["curl", "-fsSL", "--retry", "3", "-o", str(candidate), item["url"]],
                check=True,
            )
        sha = digest(candidate)
        if live:
            print(f"Local preview with current gene2pubmed SHA-256 {sha}")
        elif sha != item["sha256"]:
            if item["id"] == "pubmed":
                raise ValueError(
                    "NCBI gene2pubmed checksum differs from the release. "
                    "For a local preview, rerun with --current-pubmed."
                )
            raise ValueError(f"Unexpected SHA-256 for {candidate.name}")
        if candidate != path:
            candidate.replace(path)
        paths[item["id"]] = path
    return paths


def unpack(archive: Path) -> None:
    """Extract only the autosomal PLINK trios into a flat working directory."""
    expected = {
        f"1000G.EUR.QC.{chrom}.{suffix}"
        for chrom in CHROMS
        for suffix in ("bed", "bim", "fam")
    }
    with tarfile.open(archive, "r|gz") as source:
        for member in source:
            name = Path(member.name).name
            if name in expected and member.isfile():
                stream = source.extractfile(member)
                if stream is None:
                    raise ValueError(name)
                with (WORK / name).open("wb") as target:
                    shutil.copyfileobj(stream, target)
                expected.remove(name)
    if expected:
        raise ValueError(f"Missing panel files: {sorted(expected)}")


# The two alleles are unordered because exchanging them leaves r² unchanged.
type Key = tuple[int, bytes]


def read_scores(path: Path) -> Iterator[tuple[int, dict[Key, float]]]:
    """Stream the wide Pan-UKB file one autosome at a time."""
    chrom = 1
    scores: dict[Key, float] = {}
    with gzip.open(path, "rb") as stream:
        fields = stream.readline().split()
        af = fields.index(b"af_EUR")
        low = fields.index(b"low_confidence_EUR")
        p = fields.index(b"neglog10_pval_EUR")
        for line in stream:
            row = line.split()
            if row[0] == b"X":
                break
            if int(row[0]) != chrom:
                yield chrom, scores
                chrom = int(row[0])
                scores = {}
            if row[low] != b"false" or row[p] == b"NA" or row[af] == b"NA":
                continue
            if (
                len(row[2]) != 1
                or len(row[3]) != 1
                or not 0.05 <= float(row[af]) <= 0.95
            ):
                continue
            value = float(row[p])
            if not math.isfinite(value) or value < 0:
                raise ValueError("Invalid association score")
            scores[int(row[1]) - 1, bytes(sorted(row[2] + row[3]))] = value
    yield chrom, scores


def panel(chrom: int, scores: dict[Key, float]) -> tuple[pa.Table, np.ndarray]:
    """Join on GRCh37 position and both alleles, preserving BED row offsets."""
    prefix = f"1000G.EUR.QC.{chrom}"
    fam = (WORK / f"{prefix}.fam").read_bytes()
    if (
        len(fam.splitlines()) != SAMPLES
        or fam != (WORK / "1000G.EUR.QC.1.fam").read_bytes()
    ):
        raise ValueError(f"Sample order mismatch on chromosome {chrom}")

    indices: list[int] = []
    starts: list[int] = []
    names: list[str] = []
    values: list[float] = []
    n = 0
    with (WORK / f"{prefix}.bim").open("rb") as variants:
        for n, line in enumerate(variants, start=1):
            c, marker, _, bp, a, b = line.split()
            start = int(bp) - 1
            score = scores.get((start, bytes(sorted(a + b))))
            if score is None:
                continue
            if int(c) != chrom or start < 0 or (starts and start < starts[-1]):
                raise ValueError(f"Unexpected marker order in {prefix}")
            starts.append(start)
            indices.append(n - 1)
            names.append(marker.decode("ascii"))
            values.append(score)

    stride = (SAMPLES + 3) // 4
    bed = (WORK / f"{prefix}.bed").read_bytes()
    if not starts or bed[:3] != b"\x6c\x1b\x01" or len(bed) != 3 + n * stride:
        raise ValueError(f"Check matching and SNP-major BED layout in {prefix}")
    table = pa.table(
        {
            "chrom": pa.array([f"chr{chrom}"] * len(starts)).dictionary_encode(),
            "start": pa.array(starts, type=pa.int32()),
            "marker": names,
            "score": pa.array(values, type=pa.float32()),
            "odd": pa.array([chrom % 2] * len(starts), type=pa.uint8()),
        }
    )
    return table, np.frombuffer(bed, np.uint8, offset=3).reshape(n, stride)[indices]


def write_tracks(
    chrom: int, points: pa.Table, genotypes: np.ndarray, tracks: dict[str, BinaryIO]
) -> pa.Table:
    """Sample overview points and retain the strongest association in each bin."""
    starts = points["start"].to_numpy()
    scores = points["score"].to_numpy()
    overview = (scores >= -math.log10(5e-8)) | (
        np.random.default_rng(chrom).random(len(points)) < 0.125
    )
    selected = np.zeros((len(points), len(LEVELS)), dtype=bool)
    for k, width in enumerate(LEVELS):
        bins = starts // width
        first = np.r_[0, np.flatnonzero(np.diff(bins)) + 1]
        # Match the first maximum in file order, including at ties.
        top = np.maximum.reduceat(scores, first)
        winners = np.flatnonzero(
            scores == np.repeat(top, np.diff(np.r_[first, len(scores)]))
        )
        keep = winners[np.r_[True, np.diff(bins[winners]) != 0]]
        selected[keep, k] = True
        if width >= 8192:
            overview[keep] = True

    # PLINK stores four samples per byte, low bits first. Count allele 1.
    codes = (np.arange(256)[:, None] >> np.array([0, 2, 4, 6])) & 3
    decode = np.frombuffer(b"2.10", np.uint8)[codes]
    markers = points["marker"].to_pylist()
    levels = [tracks[str(width)] for width in LEVELS]
    for base in range(0, len(points), 8192):
        chunk = genotypes[base : base + 8192]
        calls = decode[chunk].reshape(len(chunk), -1)[:, :SAMPLES]
        for i, vector in enumerate(calls, start=base):
            pos = int(starts[i])
            key = f"chr{chrom}\t{pos}\t{pos + 1}\t{markers[i]}\t".encode()
            if not overview[i]:
                tracks["extra"].write(key + f"{scores[i]:.7g}\t{chrom % 2}\n".encode())
            line = key + vector.tobytes() + b"\n"
            tracks["all"].write(line)
            for k in selected[i].nonzero()[0]:
                levels[k].write(line)
    return points.filter(pa.array(overview))


def build(gwas: Path) -> None:
    overview = []
    with ExitStack() as stack:
        tracks = {}
        for label in ["extra", "all", *map(str, LEVELS)]:
            file = WORK / f"{label}.tsv.gz"
            writer = stack.enter_context(pysam.BGZFile(str(file), "wb1"))
            tail = b"score\todd" if label == "extra" else b"calls"
            writer.write(b"#chrom\tstart\tend\tmarker\t" + tail + b"\n")
            tracks[label] = writer
        for expected, (chrom, scores) in zip(CHROMS, read_scores(gwas), strict=True):
            if chrom != expected:
                raise ValueError("Expected chromosomes 1 through 22 in order")
            table, packed = panel(chrom, scores)
            overview.append(write_tracks(chrom, table, packed, tracks))
            print(f"chr{chrom}: {len(table):,} matched SNPs", flush=True)

    for label in tracks:
        path = WORK / f"{label}.tsv.gz"
        pysam.tabix_index(str(path), preset="bed", force=True)
    data = pa.concat_tables(overview).unify_dictionaries()
    with gzip.GzipFile(WORK / "overview.arrow.gz", "wb", compresslevel=2, mtime=0) as f:
        with pa.ipc.new_stream(f, data.schema) as arrow:
            arrow.write_table(data)


def label_scores(pubmed: Path) -> dict[int, int]:
    """Count distinct PubMed links per human Gene ID, one gene at a time."""
    scores: dict[int, int] = {}
    with gzip.open(pubmed, "rb") as f:
        if f.readline().split() != [b"#tax_id", b"GeneID", b"PubMed_ID"]:
            raise ValueError("Unexpected gene2pubmed header")
        rows = (line.split() for line in f if line.startswith(b"9606\t"))
        for gene_id, group in groupby(rows, key=lambda row: int(row[1])):
            if gene_id in scores:
                raise ValueError("Expected gene2pubmed grouped by Gene ID")
            scores[gene_id] = len({int(row[2]) for row in group})
    return scores


def genes(refseq: Path, links: Path, pubmed: Path) -> None:
    """Merge overlapping transcripts on the same strand, keeping disjoint loci."""
    scores = label_scores(pubmed)
    # Match versioned hg19 RefSeq accessions to Gene IDs before merging isoforms.
    with gzip.open(links, "rt", encoding="utf-8") as f:
        ids = {row[0]: int(row[6]) for row in csv.reader(f, delimiter="\t")}

    transcripts: dict[tuple[str, str, str, int], list[list[tuple[int, int]]]] = (
        defaultdict(list)
    )
    with gzip.open(refseq, "rt", encoding="utf-8") as f:
        autosomes = {f"chr{c}" for c in CHROMS}
        for row in csv.reader(f, delimiter="\t"):
            if row[2] not in autosomes:
                continue
            lefts, rights = (map(int, col.rstrip(",").split(",")) for col in row[9:11])
            transcripts[row[12], row[2], row[3], ids[row[1]]].append(
                list(zip(lefts, rights, strict=True))
            )

    # Transcript spans determine loci. Merge overlapping exons within each locus.
    with gzip.GzipFile(WORK / "refseq-hg19.tsv.gz", "wb", mtime=0) as out:
        out.write(b"symbol\tchrom\tstart\tlength\tstrand\tscore\texons\n")
        for (symbol, chrom, strand, gene_id), records in sorted(transcripts.items()):
            loci: list[list[tuple[int, int]]] = []
            right = -1
            for record in sorted(records):
                if record[0][0] > right:
                    loci.append([])
                loci[-1].extend(record)
                right = max(right, record[-1][1])
            for locus in loci:
                start = locus[0][0]
                end = start
                lengths: list[int] = []
                for a, b in sorted(locus):
                    if b <= end:
                        continue
                    if a <= end and lengths:
                        lengths[-1] += b - end
                    else:
                        lengths.extend([a - end, b - a])
                    end = b
                runs = ",".join(map(str, lengths))
                out.write(
                    (
                        f"{symbol}\t{chrom}\t{start}\t{end - start}\t{strand}\t"
                        f"{scores.get(gene_id, 0)}\t{runs}\n"
                    ).encode()
                )


def validate(folder: Path, *, current_pubmed: bool = False) -> None:
    """Check the file contract, the two presets and pinned fingerprints."""
    chroms = [f"chr{i}" for i in CHROMS]
    with gzip.open(folder / "overview.arrow.gz", "rb") as f:
        table = pa.ipc.open_stream(f).read_all()
        if len(table) != 1035573 or table.column_names != [
            "chrom",
            "start",
            "marker",
            "score",
            "odd",
        ]:
            raise ValueError("Unexpected overview schema or size")

    for label in ["extra", "all", *map(str, LEVELS)]:
        path = folder / f"{label}.tsv.gz"
        with pysam.TabixFile(str(path)) as track:
            if list(track.contigs) != chroms:
                raise ValueError(f"Incomplete index: {path.name}")
            if label == "all":
                hits = {}
                for region in [
                    ("chr19", 45392000, 45432000),
                    ("chr1", 109790000, 109950000),
                ]:
                    for row in track.fetch(*region):
                        _, start, end, marker, calls = row.split("\t")
                        if (
                            int(start) + 1 != int(end)
                            or len(calls) != SAMPLES
                            or set(calls) - set("012.")
                        ):
                            raise ValueError(f"Invalid record for {marker}")
                        hits[marker] = calls
                if not hits.keys() >= {"rs429358", "rs7412", "rs12740374"}:
                    raise ValueError("Missing preset markers")
    with gzip.open(folder / "refseq-hg19.tsv.gz", "rt", encoding="utf-8") as genes_file:
        labels = {
            r["symbol"]: int(r["score"])
            for r in csv.DictReader(genes_file, delimiter="\t")
        }
        if any(labels.get(symbol, 0) <= 0 for symbol in ("APOE", "SORT1")):
            raise ValueError("Missing or unscored preset genes")

    for relative, item in ARTIFACTS.items():
        path = folder / Path(relative).name
        if current_pubmed and path.name == "refseq-hg19.tsv.gz":
            continue
        if digest(path) != item["sha256"]:
            raise ValueError(f"Unexpected output checksum: {path.name}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--verify-only", action="store_true", help="Check existing outputs offline"
    )
    mode.add_argument(
        "--current-pubmed",
        action="store_true",
        help="Preview current NCBI counts without pinning label scores",
    )
    args = parser.parse_args()
    if args.verify_only:
        validate(OUT)
    else:
        paths = inputs(args.current_pubmed)
        WORK.mkdir(exist_ok=True)
        unpack(paths["panel"])
        genes(paths["genes"], paths["links"], paths["pubmed"])
        build(paths["gwas"])
        validate(WORK, current_pubmed=args.current_pubmed)
        OUT.mkdir(exist_ok=True)
        for relative in ARTIFACTS:
            target = ROOT / relative
            (WORK / target.name).replace(target)
    print("Validated the LDL overview, indexed tracks and RefSeq genes.")


if __name__ == "__main__":
    main()
