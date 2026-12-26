"""Build the autosomal LDL overview and optionally cache three signed LD regions."""

import math
from itertools import groupby
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
import pysam  # type: ignore[import-not-found]

from .files import DATA, encode
from .human import overlaps, overview, write_overview

WINDOWS = {
    "PCSK9": (1, 55000000, 56000000),
    "SORT1": (1, 109770000, 109970000),
    "APOE": (19, 45310000, 45510000),
}


def prepare(out: Path, genes: list[dict[str, Any]], cache: bool) -> None:
    tables: list[Any] = []
    peaks = []
    regions: dict[str, list[dict[str, Any]]] = {name: [] for name in WINDOWS}
    count = 0
    with pysam.BGZFile(str(DATA / "biomarkers-30780-both_sexes-irnt.tsv.bgz")) as f:
        header = next(f).decode().split()
        if header[:4] + header[18::6] != [
            "chr",
            "pos",
            "ref",
            "alt",
            "af_EUR",
            "beta_EUR",
            "se_EUR",
            "neglog10_pval_EUR",
            "low_confidence_EUR",
        ]:
            raise ValueError("Check Pan-UKB EUR column order")
        for chrom, rows in groupby(f, lambda row: row.partition(b"\t")[0]):
            if not chrom.isdigit() or not 1 <= int(chrom) <= 22:
                continue
            k = int(chrom)
            if k != len(tables) + 1:
                raise ValueError("Invalid Pan-UKB autosome order")
            positions: list[int] = []
            changes = []
            scores = []
            windows = [
                (name, lo, hi) for name, (c, lo, hi) in WINDOWS.items() if c == k
            ]
            for line in rows:
                fields = line.split(b"\t")
                ref, alt = fields[2:4]
                if (
                    fields[42] != b"false"
                    or ref not in (b"A", b"C", b"G", b"T")
                    or alt not in (b"A", b"C", b"G", b"T")
                    or b"NA" in (fields[18], fields[24], fields[30], fields[36])
                ):
                    continue
                x = int(fields[1]) - 1
                af, beta, se, score = map(float, fields[18:42:6])
                if not (
                    0 <= af <= 1
                    and se > 0
                    and score >= 0
                    and math.isfinite(beta / se)
                    and math.isfinite(se)
                    and math.isfinite(score)
                ):
                    raise ValueError(f"Invalid EUR summary statistic at {k}:{x + 1}")
                for name, lo, hi in windows:
                    if lo <= x < hi:
                        regions[name].append(
                            dict(
                                start=x,
                                ref=ref.decode(),
                                alt=alt.decode(),
                                af=af,
                                beta=beta,
                                se=se,
                                score=score,
                                index=len(positions),
                            )
                        )
                positions.append(x)
                scores.append(score)
                changes.append((ref + b" > " + alt).decode())
            bp = np.array(positions, dtype="<i4")
            if bp[0] < 0 or np.any(np.diff(bp) < 0):
                raise ValueError("Unsorted Pan-UKB positions")
            count += len(bp)
            labels = overlaps(genes, f"chr{k}", bp)
            y = np.array(scores, dtype="<f4")
            first = np.r_[0, np.flatnonzero(np.diff(bp // 8192)) + 1]
            top = np.maximum.reduceat(y, first)
            show = (y >= 5) | (y == np.repeat(top, np.diff(np.r_[first, len(bp)])))
            # The viewer reads these three regions from peaks.json in both modes.
            for name, _, _ in windows:
                for _, group in groupby(regions[name], lambda r: r["start"] // 8192):
                    candidates = list(group)
                    threshold = min(5, max(r["score"] for r in candidates))
                    for r in candidates:
                        i = r.pop("index")
                        r["genes"] = labels[i]
                        show[i] = False
                        if r["score"] >= threshold:
                            peaks.append(
                                dict(
                                    chrom=f"chr{k}",
                                    odd=k % 2,
                                    start=r["start"],
                                    change=changes[i],
                                    genes=labels[i],
                                    score=r["score"],
                                )
                            )
            tables.append(overview(k, bp, y, labels, changes, show))
            print("LDL", k, len(bp), flush=True)
    if len(tables) != 22:
        raise ValueError("Missing LDL autosomes")
    print("EUR summary statistics checked", count)
    if count != 20544030 or write_overview(out, tables) != 380803:
        raise ValueError("Unexpected LDL variant or overview count")
    (out / "peaks.json").write_bytes(encode(peaks))
    if cache:
        from . import pan_cache

        pan_cache.prepare(out, WINDOWS, regions)
