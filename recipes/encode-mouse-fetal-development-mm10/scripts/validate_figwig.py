#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
# /// script
# requires-python = ">=3.12"
# dependencies = ["figwig==0.2.0", "pybigwig==0.3.25", "numpy==2.5.1"]
# ///
"""Compare local Figwig with overlap-weighted original BigWig intervals."""

from __future__ import annotations

import csv
import json
import math
import os
import random
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
import pyBigWig  # type: ignore[import-not-found]
from figwig import FigWigReader  # type: ignore[import-not-found]
from prepare_figwig import NUMERIC_FIELDS, sample_metadata

RECIPE = Path(__file__).resolve().parents[1]
OUT = RECIPE / "output/figwig"


def rows(name: str) -> list[dict[str, str]]:
    with (RECIPE / "output" / name).open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def reference(bw: Any, chrom: str, start: int, end: int) -> float | None:
    """Mean over covered bases, computed directly from full-resolution intervals."""
    intervals = bw.intervals(chrom, start, end) or []
    total = 0.0
    covered = 0
    for a, b, value in intervals:
        overlap = min(b, end) - max(a, start)
        if overlap > 0 and math.isfinite(value):
            total += value * overlap
            covered += overlap
    return total / covered if covered else None


def main() -> None:
    os.environ.setdefault("NUMBA_CACHE_DIR", str(RECIPE / "work/figwig-numba-cache"))
    samples = rows("samples.tsv")
    names = [s["sampleId"] for s in samples]
    bigwigs = [
        pyBigWig.open(str(RECIPE / "output/bigwigs" / (n + ".bigWig"))) for n in names
    ]
    fw = FigWigReader(OUT / "h3k27ac.fw")
    assert len(names) == 24 and [t["name"] for t in fw.tracks] == names
    assert all(b.chroms() == fw.chrom_sizes for b in bigwigs)
    for sample, track in zip(samples, fw.tracks, strict=True):
        expected_metadata = sample_metadata(sample)
        assert all(
            type(track[field]) is type(value) and track[field] == value
            for field, value in expected_metadata.items()
        )
        assert track["tissue"] == sample["Sample.tissue"]
        assert track["stage"] == sample["Sample.stageLabel"]
        assert (
            track["biologicalReplicate"]
            == expected_metadata["H3K27ac.biologicalReplicate"]
        )
        assert type(track["biologicalReplicate"]) is int
        assert track["encodeFileAccession"] == sample["H3K27ac.fileAccession"]
    cases: list[dict[str, Any]] = []
    rng = random.Random(20261027)

    def add(chrom: str, start: int, end: int, size: int, reason: str) -> None:
        cases.append(
            {
                "chromosome": chrom,
                "start": start,
                "end": end,
                "binSize": size,
                "reason": reason,
            }
        )

    for r in rows("regions.tsv"):
        chrom, start, end = r["chrom"], int(r["start"]), int(r["end"])
        add(chrom, start - 20, start + 20, 1, "retained left edge per-base")
        add(chrom, end - 20, end + 20, 1, "retained right edge per-base")
        add(chrom, start - 2000, start + 3000, 1000, "partial-coverage coarse bins")
        add(chrom, start - 10000, start - 9000, 100, "uncovered")
        tile = ((start + end) // 2 // 16384) * 16384
        add(chrom, tile - 17, tile + 19, 1, "tile boundary")
        add(chrom, tile - 1001, tile + 1999, 1000, "unaligned tile-crossing bins")
        for i in range(10):
            a = rng.randrange(start, end - 10001)
            add(
                chrom,
                a,
                a + (97 if i < 5 else 5003),
                1 if i < 5 else 1000,
                "seeded random retained window",
            )
    for r in rows("elements.tsv"):
        add(
            r["chrom"],
            int(r["start"]),
            int(r["end"]),
            int(r["end"]) - int(r["start"]),
            r["name"] + " exact interval mean",
        )
    zero_count = 0
    observed_records = 0
    zero_examples: list[dict[str, Any]] = []
    for track_index, bw in enumerate(bigwigs):
        for r in rows("regions.tsv"):
            intervals = bw.intervals(r["chrom"], int(r["start"]), int(r["end"])) or []
            assert intervals, (names[track_index], r["chrom"])
            assert all(math.isfinite(v) and v >= 0 for _, _, v in intervals)
            observed_records += len(intervals)
            zeros = [(a, b) for a, b, v in intervals if v == 0]
            zero_count += len(zeros)
            if zeros and len(zero_examples) < 8:
                a, _ = zeros[len(zeros) // 2]
                zero_examples.append(
                    {
                        "sampleId": names[track_index],
                        "chromosome": r["chrom"],
                        "position": a,
                    }
                )
                add(r["chrom"], a, a + 1, 1, "genuine measured zero")
    base_count = 0
    bin_count = 0
    max_error = 0.0
    for case in cases:
        chrom, start, end, size = (
            case["chromosome"],
            case["start"],
            case["end"],
            case["binSize"],
        )
        actual = fw.read(
            [chrom], [start], width=end - start, tracks=names, dtype="float32", n_jobs=8
        )[0]
        case["expected"] = []
        for index, bw in enumerate(bigwigs):
            values = np.asarray(bw.values(chrom, start, end), dtype=np.float32)
            np.testing.assert_array_equal(actual[index], values, strict=True)
            base_count += len(values)
            expected = [
                reference(bw, chrom, a, min(a + size, end))
                for a in range(start, end, size)
            ]
            case["expected"].append(expected)
            for bin_index, a in enumerate(range(start, end, size)):
                part = actual[index, a - start : min(a + size, end) - start]
                finite = part[np.isfinite(part)]
                mean = float(np.mean(finite, dtype=np.float64)) if len(finite) else None
                target = expected[bin_index]
                assert (mean is None) == (target is None)
                if target is not None:
                    assert mean is not None
                    error = abs(mean - target)
                    max_error = max(max_error, error)
                    assert error <= 1e-10 * max(1.0, abs(target)), (
                        case,
                        names[index],
                        mean,
                        target,
                    )
                bin_count += 1
    result = {
        "samples": names,
        "tolerance": {"absolute": 1e-9, "relative": 1e-10},
        "cases": cases,
    }
    (OUT / "numeric-reference.json").write_text(
        json.dumps(result, allow_nan=False) + "\n"
    )
    report = {
        "tracks": len(names),
        "sampleMetadataValues": sum(len(sample) for sample in samples),
        "numericMetadataColumns": len(NUMERIC_FIELDS),
        "metadataValueTypesMatch": True,
        "chromosomes": fw.chrom_sizes,
        "cases": len(cases),
        "exactFloat32BaseComparisons": base_count,
        "coverageAwareMeanComparisons": bin_count,
        "maximumMeanAbsoluteError": max_error,
        "originalRecordsCheckedFiniteNonnegative": observed_records,
        "explicitZeroRecords": zero_count,
        "zeroExamples": zero_examples,
        "nanOutsideRetainedRegions": True,
        "seed": 20261027,
    }
    (OUT / "python-validation.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    for bw in bigwigs:
        bw.close()


if __name__ == "__main__":
    main()
