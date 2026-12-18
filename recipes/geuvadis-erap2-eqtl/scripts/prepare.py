#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#     "numpy==2.4.6", "scipy==1.18.1", "pysam==0.24.0",
#     "pyarrow==24.0.0", "py2bit==1.0.1",
# ]
# ///
"""Scan ERAP2 expression against matched autosomal SNPs and index dosage windows."""

import argparse
import csv
import gzip
import hashlib
import json
import subprocess
import tarfile
from collections import defaultdict
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path
from typing import Any, BinaryIO

import numpy as np  # type: ignore[import-not-found]
import py2bit  # type: ignore[import-not-found]
import pyarrow as pa  # type: ignore[import-not-found]
import pysam  # type: ignore[import-not-found]
from scipy.special import stdtr  # type: ignore[import-untyped]

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
RAW = ROOT / "download"
WORK = ROOT / "work"
META = json.loads((ROOT / "provenance.json").read_text(encoding="utf-8"))
LEVELS = META["parameters"]["binWidths"]
AUTOSOMES = [f"chr{k}" for k in range(1, 23)]
PANEL = WORK / "1000G_EUR_Phase3_plink"


def digest(path: Path) -> str:
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def acquire(published_genes: bool, current_labels: bool) -> None:
    for folder in (RAW, WORK, OUT):
        folder.mkdir(exist_ok=True)
    sources = META["sources"]
    if published_genes:
        # The NCBI literature links change daily. The released gene track
        # preserves the exact label priorities without requiring an old dump.
        dist = META["distribution"]
        sources = [
            s
            for s in sources
            if s["file"] in {"expression.txt.gz", "panel.tgz", "hg19.2bit"}
        ] + [
            dict(
                file="genes.json.gz",
                url=dist["baseUrl"] + "genes.json.gz",
                sha256=dist["artifacts"]["output/genes.json.gz"]["sha256"],
            )
        ]
    for source in sources:
        live = current_labels and source["file"] == "gene2pubmed.gz"
        path = RAW / ("current-gene2pubmed.gz" if live else source["file"])
        if not path.exists():
            tmp = path.with_suffix(".part")
            subprocess.run(
                ["curl", "-fLsS", "--retry", "3", "-o", str(tmp), source["url"]],
                check=True,
            )
            if not live and digest(tmp) != source["sha256"]:
                raise ValueError(
                    f"Bad download: {path.name}. Check the pinned version in README.md."
                )
            tmp.replace(path)
        elif not live and digest(path) != source["sha256"]:
            raise ValueError(f"Changed input: {path.name}")
    with tarfile.open(RAW / "panel.tgz") as archive:
        archive.extractall(WORK, filter="data")


def donors(k: int) -> list[str]:
    path = PANEL / f"1000G.EUR.QC.{k}.fam"
    return [line.split()[1] for line in path.read_text(encoding="utf-8").splitlines()]


def phenotype(ids: list[str]) -> tuple[list[int], np.ndarray]:
    with gzip.open(RAW / "expression.txt.gz", "rt", encoding="utf-8") as f:
        header = next(f).split()[4:]
        target = META["parameters"]["gene"] + "."
        values = next(line for line in f if line.startswith(target)).split()[4:]
    by_id = dict(zip(header, values, strict=True))
    order = [i for i, donor in enumerate(ids) if donor in by_id]
    if len(set(ids)) != len(ids) or len(by_id) != len(header) or len(order) != 344:
        raise ValueError("Unexpected donor match")
    trait = np.log1p([float(by_id[ids[i]]) for i in order])
    trait -= trait.mean()
    return order, trait / np.linalg.norm(trait)


def build_genes(current_labels: bool) -> list[dict[str, Any]]:
    """Construct autosomal hg19 loci and give more studied genes label priority."""
    links_file = "current-gene2pubmed.gz" if current_labels else "gene2pubmed.gz"
    with gzip.open(RAW / links_file, "rb") as f:
        links = (r.split() for r in f if r.startswith(b"9606\t"))
        priority = {
            gene: len({r[2] for r in rows})
            for gene, rows in groupby(links, key=lambda x: int(x[1]))
        }

    with gzip.open(RAW / "ncbiRefSeqLink.txt.gz", "rt", encoding="utf-8") as f:
        ids = {r[0]: int(r[6]) for r in csv.reader(f, delimiter="\t")}

    # Keep distinct loci of one symbol apart, even on the same chromosome.
    models: dict[tuple[str, str, str, int], list[list[tuple[int, int]]]] = defaultdict(
        list
    )
    with gzip.open(RAW / "ncbiRefSeq.txt.gz", "rt", encoding="utf-8") as f:
        for r in csv.reader(f, delimiter="\t"):
            if r[2] not in AUTOSOMES:
                continue
            starts, ends = (
                list(map(int, col.strip(",").split(","))) for col in r[9:11]
            )
            models[r[12], r[2], r[3], ids[r[1]]].append(
                list(zip(starts, ends, strict=True))
            )

    genes = []
    for (symbol, chrom, strand, gene_id), transcripts in sorted(models.items()):
        spans: list[list[tuple[int, int]]] = []
        last = -1
        for transcript in sorted(transcripts):
            if transcript[0][0] > last:
                spans.append([])
            spans[-1].extend(transcript)
            last = max(last, transcript[-1][1])
        for exons in spans:
            # Alternate gap and exon lengths, starting with a zero gap.
            start = end = exons[0][0]
            runs: list[int] = []
            for left, right in sorted(exons):
                if end >= right:
                    continue
                if runs and left <= end:
                    runs[-1] += right - end
                else:
                    runs.extend([left - end, right - left])
                end = right
            genes.append(
                dict(
                    chrom=chrom,
                    label=symbol,
                    symbol=symbol,
                    locus=symbol,
                    description="",
                    strand=strand,
                    start=start,
                    end=end,
                    score=float(priority.get(gene_id, 0)),
                    exons=",".join(map(str, runs)),
                )
            )
    return sorted(genes, key=lambda g: (int(g["chrom"][3:]), g["start"]))


def overlaps(chrom: str, bp: np.ndarray, genes: list[dict[str, Any]]) -> list[str]:
    """Gene bodies include introns. Report all overlaps in symbol order."""
    result = [""] * len(bp)
    for gene in sorted(
        (g for g in genes if g["chrom"] == chrom), key=lambda g: g["symbol"]
    ):
        lo, hi = bp.searchsorted([gene["start"], gene["end"]])
        for j in range(lo, hi):
            result[j] += (", " if result[j] else "") + gene["symbol"]
    return [v or "None" for v in result]


def allele_change(ref: str, pair: str) -> str:
    if ref == pair[0]:
        return f"{ref} > {pair[1]}"
    if ref == pair[1]:
        return f"{ref} > {pair[0]}"
    return f"Unresolved ({pair[0]}/{pair[1]})"


def scan(
    k: int,
    ids: list[str],
    order: list[int],
    y: np.ndarray,
    streams: dict[int, BinaryIO],
    genes: list[dict[str, Any]],
    sequence: str,
    offset: int,
) -> pa.Table:
    if donors(k) != ids:
        raise ValueError(f"Sample order changed on {k}")
    prefix = PANEL / f"1000G.EUR.QC.{k}"
    raw = np.memmap(str(prefix) + ".bed", dtype="u1", mode="r")
    if raw[:3].tobytes() != bytes([108, 27, 1]):
        raise ValueError("Expected SNP-major PLINK BED")
    blocks = raw[3:].reshape(-1, (len(ids) + 3) // 4)
    indices, positions, names, alleles = [], [], [], []
    with Path(str(prefix) + ".bim").open(encoding="utf-8") as f:
        for i, line in enumerate(f):
            chrom, marker, _, pos, a, b = line.split()
            if int(chrom) != k:
                raise ValueError("Unexpected chromosome")
            if {a, b} <= {"A", "C", "G", "T"} and a != b:
                indices.append(i)
                positions.append(int(pos) - 1)
                names.append(marker)
                alleles.append(a + b)
    if i + 1 != len(blocks) or min(positions) < 0 or any(np.diff(positions) < 0):
        raise ValueError("BED and BIM disagree or unsorted coordinates")
    # Decode just the matched donors. Code 1 is missing, represented here as 3.
    byte, shift = np.divmod(order, 4)
    dosage = np.empty((len(indices), len(y)), dtype="u1")
    score = np.full(len(indices), np.nan)
    for first in range(0, len(indices), 8192):
        chunk = slice(first, first + 8192)
        calls = dosage[chunk]
        codes = (blocks[indices[chunk]][:, byte] >> (2 * shift).astype("u1")) & 3
        calls[:] = np.array([2, 3, 1, 0], dtype="u1")[codes]
        good = (calls.max(1) < 3) & (calls.min(1) != calls.max(1))
        x = calls[good].astype(float)
        x -= x.mean(axis=1, keepdims=True)
        r = np.einsum("ij,j->i", x, y) / np.linalg.norm(x, axis=1)
        df = len(y) - 2
        score[chunk][good] = -np.log10(
            2 * stdtr(df, -abs(r) * np.sqrt(df / (1 - r * r)))
        )
    valid = np.flatnonzero(np.isfinite(score))
    bp = np.array(positions, dtype="i4")[valid]
    scores = score[valid]
    labels = [names[j] for j in valid]
    chrom = f"chr{k}"
    symbols = overlaps(chrom, bp, genes)
    changes = [allele_change(sequence[positions[j]].upper(), alleles[j]) for j in valid]
    # Keep one strongest marker per nonempty bin, resolving ties by input order.
    overview = (scores >= 5) | (np.random.default_rng(k).random(len(bp)) < 0.035)
    tiers: dict[int, np.ndarray] = {}
    for width in LEVELS:
        bins = bp // width
        firsts = np.r_[0, np.flatnonzero(np.diff(bins)) + 1]
        peaks = np.maximum.reduceat(scores, firsts)
        hits = np.flatnonzero(
            scores == np.repeat(peaks, np.diff(np.r_[firsts, len(bp)]))
        )
        tiers[width] = hits[np.r_[True, np.diff(bins[hits]) != 0]]
        if width >= 8192:
            overview[tiers[width]] = True
    # Use the same displayed score in the Arrow and indexed layers.
    display = scores[overview].astype("f4")
    display_scores = iter(display.tolist())
    flags = np.zeros((len(bp), len(LEVELS)), dtype=bool)
    for col, width in enumerate(LEVELS):
        flags[tiers[width], col] = True
    targets = [streams[w] for w in LEVELS]
    tail = f"\t{offset}\t{len(sequence)}\t".encode()
    encoded = dosage[valid] + 48
    for j, start in enumerate(bp.tolist()):
        text = str(next(display_scores)) if overview[j] else f"{scores[j]:.9g}"
        row = (
            f"{chrom}\t{start}\t{start + 1}\t{labels[j]}\t{text}\t{k % 2}\t"
            f"{symbols[j]}\t{changes[j]}"
        ).encode()
        streams[-1].write(row + b"\n")
        ld = row + tail + encoded[j].tobytes() + b"\n"
        streams[0].write(ld)
        for col in flags[j].nonzero()[0]:
            targets[col].write(ld)
    print(k, len(valid), labels[scores.argmax()], scores.max(), flush=True)
    return pa.table(
        {
            "chrom": pa.array([f"chr{k}"] * int(overview.sum())).dictionary_encode(),
            "start": bp[overview],
            "marker": [labels[j] for j in np.flatnonzero(overview)],
            "genes": pa.array(
                [symbols[j] for j in np.flatnonzero(overview)]
            ).dictionary_encode(),
            "change": pa.array(
                [changes[j] for j in np.flatnonzero(overview)]
            ).dictionary_encode(),
            "score": display,
            "odd": np.full(overview.sum(), k % 2, "u1"),
        }
    )


def build(published_genes: bool, current_labels: bool) -> None:
    acquire(published_genes, current_labels)
    if published_genes:
        with gzip.open(RAW / "genes.json.gz", "rt", encoding="utf-8") as gene_file:
            genes = json.load(gene_file)
    else:
        genes = build_genes(current_labels)
    with gzip.GzipFile(OUT / "genes.json.gz", "wb", mtime=0) as sink:
        sink.write(json.dumps(genes, separators=(",", ":")).encode())
    if len(genes) != META["outputs"]["genes"]["recordCount"]:
        raise ValueError("Unexpected gene count")
    ids = donors(1)
    order, y = phenotype(ids)
    files = {width: OUT / f"{width}.tsv.gz" for width in LEVELS}
    files[0] = OUT / "all.tsv.gz"
    files[-1] = OUT / "detail.tsv.gz"
    with ExitStack() as stack:
        streams = {
            w: stack.enter_context(pysam.BGZFile(str(p), "wb1"))
            for w, p in files.items()
        }
        for width, stream in streams.items():
            columns = b"#chrom\tstart\tend\tmarker\tscore\todd\tgenes\tchange"
            if width != -1:
                columns += b"\toffset\tchromSize\tcalls"
            stream.write(columns + b"\n")
        reference = py2bit.open(str(RAW / "hg19.2bit"))
        stack.callback(reference.close)
        tables = []
        offset = 0
        for k, chrom in enumerate(AUTOSOMES, 1):
            sequence = reference.sequence(chrom)
            tables.append(scan(k, ids, order, y, streams, genes, sequence, offset))
            offset += len(sequence)
            del sequence
    for path in files.values():
        pysam.tabix_index(str(path), preset="bed", force=True)
    summary = pa.concat_tables(tables).unify_dictionaries()
    with (
        gzip.GzipFile(OUT / "overview.arrow.gz", "wb", mtime=0) as f,
        pa.ipc.new_stream(f, summary.schema) as writer,
    ):
        writer.write_table(summary)


def verify(current_labels: bool) -> None:
    for filename, record in META["distribution"]["artifacts"].items():
        path = ROOT / filename
        if current_labels and path.name == "genes.json.gz":
            # A local preview may differ only in which labels get priority.
            with gzip.open(path, "rt", encoding="utf-8") as file:
                genes = json.load(file)
            for gene in genes:
                del gene["score"]
            data = json.dumps(genes, separators=(",", ":")).encode()
            if hashlib.sha256(data).hexdigest() != META["validation"]["lociSha256"]:
                raise ValueError("Gene models changed")
            continue
        if (
            path.stat().st_size != record["fileSizeBytes"]
            or digest(path) != record["sha256"]
        ):
            raise ValueError(f"Unexpected output: {filename}")
        if filename.endswith(".tsv.gz"):
            with pysam.TabixFile(str(path)) as indexed:
                if indexed.contigs != AUTOSOMES or not next(
                    indexed.fetch("chr5", 95980000, 96520000), None
                ):
                    raise ValueError(f"Missing ERAP2 records in {filename}")
    if current_labels:
        print("Preview verified with local label priorities. Do not publish.")
    else:
        print("All release files match.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify-only", action="store_true")
    mode.add_argument("--published-genes", action="store_true")
    mode.add_argument("--current-labels", action="store_true")
    args = parser.parse_args()
    if not args.verify_only:
        build(args.published_genes, args.current_labels)
    verify(args.current_labels)
