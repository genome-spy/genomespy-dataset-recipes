"""Build GRCh37 RefSeq gene spans, merged exons and symbol scores."""

import csv
import gzip
from collections import defaultdict
from itertools import groupby
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
import pyarrow as pa  # type: ignore[import-not-found]
import pysam  # type: ignore[import-not-found]

from .files import DATA


def check_phase3(samples: list[str]) -> None:
    """Only accept matched donors from the public 2,504-sample release."""
    with (DATA / "phase3.tsv").open(encoding="utf-8") as source:
        panel = {r["sample"] for r in csv.DictReader(source, delimiter="\t")}
    if (
        len(panel) != 2504
        or len(set(samples)) != len(samples)
        or not panel.issuperset(samples)
    ):
        raise ValueError("Expected distinct public Phase 3 samples")


def refseq(path: Path) -> list[dict[str, Any]]:
    # Distinct human publications per Gene ID. Read one group at a time.
    scores = {}
    with gzip.open(DATA / "gene2pubmed.gz", "rb") as stream:
        if next(stream).split() != [b"#tax_id", b"GeneID", b"PubMed_ID"]:
            raise ValueError("Unexpected NCBI Gene header")
        rows = (r.split() for r in stream if r.startswith(b"9606\t"))
        for key, group in groupby(rows, lambda r: int(r[1])):
            if key in scores:
                raise ValueError("Gene IDs must be grouped")
            scores[key] = len({r[2] for r in group})
    with gzip.open(DATA / "ncbiRefSeqLink.txt.gz", "rt", encoding="utf-8") as source:
        ids = {r[0]: int(r[6]) for r in csv.reader(source, delimiter="\t")}
    by_symbol = defaultdict(list)
    autosomes = {f"chr{k}" for k in range(1, 23)}
    with gzip.open(DATA / "ncbiRefSeq.txt.gz", "rt", encoding="utf-8") as source:
        for r in csv.reader(source, delimiter="\t"):
            if r[2] not in autosomes:
                continue
            left, right = (map(int, s.rstrip(",").split(",")) for s in r[9:11])
            by_symbol[r[12], r[2], r[3], ids[r[1]]].append(
                (int(r[4]), int(r[5]), list(zip(left, right, strict=True)))
            )
    genes = []
    for (symbol, chrom, strand, gene_id), transcripts in sorted(by_symbol.items()):
        # Split disjoint loci even when symbol, contig and strand agree.
        loci: list[list[tuple[int, int]]] = []
        rightmost = -1
        for start, end, exons in sorted(transcripts):
            if start > rightmost:
                loci.append([])
            rightmost = max(rightmost, end)
            loci[-1].extend(exons)
        for locus in loci:
            merged: list[tuple[int, int]] = []
            for a, b in sorted(locus):
                if merged and a <= merged[-1][1]:
                    prev = merged.pop()
                    a, b = prev[0], max(prev[1], b)
                merged.append((a, b))
            start = cursor = merged[0][0]
            spans = []
            for a, b in merged:
                spans.extend([a - cursor, b - a])
                cursor = b
            genes.append(
                dict(
                    symbol=symbol,
                    chrom=chrom,
                    start=start,
                    length=cursor - start,
                    strand=strand,
                    score=scores.get(gene_id, 0),
                    exons=",".join(map(str, spans)),
                )
            )
    with gzip.GzipFile(path, "wb", mtime=0) as f:
        f.write(("\t".join(genes[0]) + "\n").encode())
        for gene in genes:
            f.write(("\t".join(map(str, gene.values())) + "\n").encode())
    return genes


def overlaps(genes: list[dict[str, Any]], chrom: str, bp: np.ndarray) -> list[str]:
    labels = [""] * len(bp)
    for gene in genes:
        if gene["chrom"] == chrom:
            start = gene["start"]
            a, b = bp.searchsorted([start, start + gene["length"]])
            for i in range(a, b):
                labels[i] += (", " if labels[i] else "") + gene["symbol"]
    return [s or "None" for s in labels]


def overview(
    k: int,
    bp: np.ndarray,
    score: np.ndarray,
    labels: list[str],
    changes: list[str],
    show: np.ndarray,
    markers: list[str] | None = None,
) -> Any:
    indices = np.flatnonzero(show)
    columns = {
        "chrom": pa.array([f"chr{k}"] * len(indices)).dictionary_encode(),
        "start": bp[show],
    }
    if markers is not None:
        columns["marker"] = markers
    columns.update(
        genes=pa.array([labels[i] for i in indices]).dictionary_encode(),
        change=pa.array([changes[i] for i in indices]).dictionary_encode(),
        score=score[show].astype("<f4"),
        odd=np.full(len(indices), k % 2, "u1"),
    )
    return pa.table(columns)


def index_tracks(out: Path, tables: list[Any], tracks: list[str]) -> int:
    for key in tracks:
        path = str(out / f"{key}.tsv.bgz")
        pysam.tabix_index(path, preset="bed", force=True)
        with pysam.TabixFile(path) as tabix:
            if tabix.contigs != [f"chr{i}" for i in range(1, 23)]:
                raise ValueError(f"Incomplete index for {key}")
            for chrom in tabix.contigs:
                next(tabix.fetch(chrom))
    return write_overview(out, tables)


def write_overview(out: Path, tables: list[Any]) -> int:
    table = pa.concat_tables(tables).unify_dictionaries()
    with (
        gzip.GzipFile(out / "overview.arrow.bgz", "wb", compresslevel=2, mtime=0) as f,
        pa.ipc.new_stream(f, table.schema) as arrow,
    ):
        arrow.write_table(table)
    return len(table)
