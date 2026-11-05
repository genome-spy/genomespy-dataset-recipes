#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "figwig @ git+https://github.com/jmschrei/figwig.git@e900897b1965a6dd734172fa48ff82f711a795e1",
#   "numpy==2.5.4",
#   "pybigwig==0.3.25",
# ]
# ///
"""Validate local chr1 signal values, metadata and stored summary levels."""

from __future__ import annotations

import argparse
import json
import math
import os
import random
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
import pyBigWig  # type: ignore[import-not-found]

RECIPE = Path(__file__).resolve().parents[1]
CHROM = "chr1"
CHROM_LENGTH = 195_471_971
TILE = 16_384
ZOOMS = 4
SEED = 20261029
WINDOW = 2048
BIN = 257


def observed_mean(intervals: Any, start: int, end: int) -> float | None:
    """Calculate the covered-base mean directly from full-resolution intervals."""
    terms = []
    count = 0
    for left, right, value in intervals:
        overlap = min(int(right), end) - max(int(left), start)
        if overlap > 0 and math.isfinite(value):
            terms.append(float(value) * overlap)
            count += overlap
    return math.fsum(terms) / count if count else None


def window_start(position: int) -> int:
    """Place a short window around a coordinate within the real chromosome."""
    return max(0, min(int(position) - WINDOW // 2, CHROM_LENGTH - WINDOW))


def common_windows(bounds: tuple[int, int]) -> list[tuple[str, int]]:
    """Cover retained ends, chromosome ends, a tile edge and seeded positions."""
    start, end = bounds
    if not 0 <= start < end <= CHROM_LENGTH or end - start < WINDOW:
        raise ValueError("Validation requires at least 2048 retained chr1 bases")
    middle_tile = ((start + end) // 2 // TILE) * TILE
    cases = [
        ("retained left edge", start),
        ("retained right edge", end - WINDOW),
        ("chromosome left edge", 0),
        ("chromosome right edge", CHROM_LENGTH - WINDOW),
        ("tile boundary", window_start(middle_tile)),
    ]
    rng = random.Random(SEED)
    cases.extend(
        (f"seeded retained window {index + 1}", rng.randrange(start, end - WINDOW + 1))
        for index in range(8)
    )
    # Full-chromosome runs share the retained and chromosome endpoints.
    seen: set[int] = set()
    unique = []
    for reason, position in cases:
        if position not in seen:
            unique.append((reason, position))
            seen.add(position)
    return unique


def compare_window(
    bw: Any, actual: Any, start: int, sample_id: str
) -> dict[str, int | float]:
    """Compare exact float32 bases and independent overlap-weighted means."""
    end = start + WINDOW
    expected = np.asarray(bw.values(CHROM, start, end, numpy=True), dtype=np.float32)
    if expected.shape != (WINDOW,):
        raise ValueError(f"Unexpected BigWig value shape for {sample_id}")
    np.testing.assert_array_equal(
        actual,
        expected,
        strict=True,
        err_msg=f"Raw-value mismatch for {sample_id} at {CHROM}:{start}-{end}",
    )
    intervals = bw.intervals(CHROM, start, end) or ()
    checked = 0
    maximum_error = 0.0
    for left in range(start, end, BIN):
        right = min(left + BIN, end)
        target = observed_mean(intervals, left, right)
        values = actual[left - start : right - start]
        finite = values[np.isfinite(values)]
        measured = float(np.mean(finite, dtype=np.float64)) if len(finite) else None
        if (target is None) != (measured is None):
            raise ValueError(f"Missing-mean mismatch for {sample_id} at {left}-{right}")
        if target is not None and measured is not None:
            error = abs(target - measured)
            maximum_error = max(maximum_error, error)
            if not math.isclose(target, measured, rel_tol=1e-10, abs_tol=1e-10):
                raise ValueError(
                    f"Observed-mean mismatch for {sample_id} at {left}-{right}"
                )
        checked += 1
    return {
        "baseComparisons": WINDOW,
        "missingBaseComparisons": int(np.count_nonzero(np.isnan(expected))),
        "zeroBaseComparisons": int(np.count_nonzero(expected == 0)),
        "observedMeanComparisons": checked,
        "maximumMeanAbsoluteError": maximum_error,
    }


def summary_pyramid(
    fw: Any, names: list[str], stored_tiles: Any
) -> list[dict[str, int | float]]:
    """Check all stored bins against the preceding level's rounded-sum pyramid."""
    previous = stored_tiles
    expected_shape = (len(names), math.ceil(CHROM_LENGTH / TILE))
    if previous.shape != expected_shape or previous.dtype != np.float32:
        raise ValueError("Unexpected tile-summary shape or dtype")
    if not np.all(np.isfinite(previous)):
        raise ValueError("Non-finite stored tile sums")
    levels: list[dict[str, int | float]] = [
        {"level": 0, "binSize": TILE, "binsPerTrack": previous.shape[1]}
    ]
    for level in range(1, ZOOMS + 1):
        current = fw.tile_sums(tracks=names, chroms=CHROM, level=level)
        expected_shape = (len(names), math.ceil(CHROM_LENGTH / (TILE * 4**level)))
        if current.shape != expected_shape or current.dtype != np.float64:
            raise ValueError(f"Unexpected zoom-summary shape or dtype at level {level}")
        padding = (-previous.shape[1]) % 4
        padded = np.pad(previous.astype(np.float64), ((0, 0), (0, padding)))
        expected = padded.reshape(len(names), -1, 4).sum(axis=2, dtype=np.float64)
        np.testing.assert_allclose(
            current,
            expected,
            rtol=1e-12,
            atol=1e-12,
            err_msg=f"Stored summary pyramid differs at level {level}",
        )
        levels.append(
            {
                "level": level,
                "binSize": TILE * 4**level,
                "binsPerTrack": current.shape[1],
                "maximumPyramidAbsoluteError": float(
                    np.max(np.abs(current - expected))
                ),
            }
        )
        previous = current
    return levels


def base_summary_anchors(
    bw: Any,
    stored_tiles: Any,
    bounds: tuple[int, int],
    records: dict[str, Any],
    sample_id: str,
) -> dict[str, int | float]:
    """Anchor stored base summaries to raw signal, including a known nonzero tile."""
    tiles = {
        ((bounds[0] + bounds[1]) // 2) // TILE,
        (CHROM_LENGTH - 1) // TILE,
    }
    signal_position = records.get("firstSignal")
    if signal_position is not None:
        if (
            not isinstance(signal_position, int)
            or not bounds[0] <= signal_position < bounds[1]
        ):
            raise ValueError(f"Invalid first-signal coordinate for {sample_id}")
        tiles.add(signal_position // TILE)
    elif records.get("coveredBases", 0) > records.get("zeroBases", 0):
        raise ValueError(f"Missing first-signal coordinate for {sample_id}")
    nonzero = anchored = 0
    maximum_error = 0.0
    for tile in sorted(tiles):
        start = tile * TILE
        end = min(start + TILE, CHROM_LENGTH)
        values = np.asarray(bw.values(CHROM, start, end, numpy=True), dtype=np.float32)
        if values.shape != (end - start,):
            raise ValueError(f"Unexpected BigWig base-summary shape for {sample_id}")
        expected = np.float32(np.nansum(values, dtype=np.float64))
        actual = stored_tiles[tile]
        np.testing.assert_equal(
            actual,
            expected,
            err_msg=f"Base-summary mismatch for {sample_id} at {CHROM}:{start}-{end}",
        )
        maximum_error = max(maximum_error, abs(float(actual) - float(expected)))
        nonzero += int(expected != 0)
        if signal_position is not None and tile == signal_position // TILE:
            if not expected > 0:
                raise ValueError(f"First-signal tile is zero for {sample_id}")
            anchored += 1
    return {
        "baseSummaryComparisons": len(tiles),
        "nonzeroBaseSummaryComparisons": nonzero,
        "signalBaseSummaryAnchors": anchored,
        "maximumBaseSummaryAbsoluteError": maximum_error,
    }


def regional_summary_index(fw: Any, names: list[str], required: bool) -> dict[str, Any]:
    """Require a usable index and compare regional reads with complete summaries."""
    index_bytes = fw._summary_index_bytes()
    locator = fw._metadata.get("org.figwig.summary-restarts")
    if index_bytes <= 0 and not required:
        return {"present": False, "required": False}
    if index_bytes <= 0 or not locator or locator.get("version") != 2:
        raise ValueError("Figwig lacks a usable version-2 regional summary index")
    ids = np.arange(len(names), dtype=np.int64)
    compared = 0
    for level in range(ZOOMS + 1):
        complete = fw.tile_sums(tracks=names, chroms=CHROM, level=level)
        total = complete.shape[1]
        bin_size = TILE * 4**level
        for position in (3_000_000, 80_000_000, 162_000_000):
            left = position // bin_size
            right = min(total, left + 17)
            regional = fw._summary_bins(ids, level, [(left, right)], total)
            np.testing.assert_array_equal(regional, complete[:, left:right])
            compared += regional.size
    return {
        "present": True,
        "required": required,
        "indexLocator": locator,
        "indexBytes": index_bytes,
        "regionalValuesCompared": compared,
        "regionalValuesIdentical": True,
    }


def validate(
    items: list[dict[str, Any]],
    output: Path,
    bounds: tuple[int, int],
    reports: list[dict[str, Any]],
    workers: int,
    work: Path,
) -> dict[str, Any]:
    """Validate every selected track without allocating chromosome-sized arrays."""
    os.environ.setdefault("NUMBA_CACHE_DIR", str(RECIPE / "work/numba-cache"))

    from figwig import FigWigReader  # type: ignore[import-not-found]
    from prepare import metadata

    if not items or workers < 1:
        raise ValueError("Validation needs tracks and at least one worker")
    names = [str(item["sampleId"]) for item in items]
    if len(set(names)) != len(names):
        raise ValueError("Duplicate selected sample identities")
    fw = FigWigReader(output / "chromatin.fw", verify=True)
    if fw.chrom_sizes != {CHROM: CHROM_LENGTH} or fw.genome != "mm10":
        raise ValueError("Figwig chromosome table or assembly changed")
    if fw.tile != TILE or fw.order != "positions":
        raise ValueError("Figwig tile size or storage order changed")
    if [track["name"] for track in fw.tracks] != names:
        raise ValueError("Figwig track identities or order changed")
    index_validation = regional_summary_index(
        fw, names, required=bounds == (0, CHROM_LENGTH)
    )
    metadata_count = 0
    for item, track in zip(items, fw.tracks, strict=True):
        if track["dtype"] != "float32":
            raise ValueError(f"Unexpected declared dtype for {item['sampleId']}")
        expected = {
            **metadata(item),
            "tissue": item["tissue"],
            "stage": item["stageLabel"],
            "mark": item["mark"],
            "biologicalReplicate": item["biologicalReplicate"],
            "encodeFileAccession": item["accession"],
        }
        for key, value in expected.items():
            if (
                key not in track
                or type(track[key]) is not type(value)
                or track[key] != value
            ):
                raise ValueError(f"Typed metadata mismatch: {item['sampleId']} {key}")
            metadata_count += 1

    stored_tiles = fw.tile_sums(tracks=names, chroms=CHROM, level=0)
    levels = summary_pyramid(fw, names, stored_tiles)
    cases = common_windows(bounds)
    actual_cases = [
        fw.read(
            CHROM, [start], width=WINDOW, tracks=names, dtype="float32", n_jobs=workers
        )[0]
        for _, start in cases
    ]
    by_sample = {
        str(item["sampleId"]): report["records"]
        for item, report in zip(items, reports, strict=True)
    }
    if set(by_sample) != set(names):
        raise ValueError("Extraction reports do not match the selected tracks")
    for item, report in zip(items, reports, strict=True):
        if report["selection"]["accession"] != item["accession"]:
            raise ValueError(
                "Extraction report accession differs from the selected source"
            )
    counters: dict[str, int | float] = {
        "baseComparisons": 0,
        "missingBaseComparisons": 0,
        "zeroBaseComparisons": 0,
        "observedMeanComparisons": 0,
        "maximumMeanAbsoluteError": 0.0,
        "baseSummaryComparisons": 0,
        "nonzeroBaseSummaryComparisons": 0,
        "signalBaseSummaryAnchors": 0,
        "maximumBaseSummaryAbsoluteError": 0.0,
    }
    targeted: list[dict[str, Any]] = []
    exercised: set[tuple[str, str]] = set()

    def accumulate(result: dict[str, int | float]) -> None:
        for key, value in result.items():
            counters[key] = (
                max(counters[key], value)
                if key.startswith("maximum")
                else counters[key] + value
            )

    for index, item in enumerate(items):
        name = names[index]
        bw = pyBigWig.open(str(RECIPE / reports[index]["artifact"]["path"]))
        if bw is None:
            raise ValueError(f"Cannot open local BigWig for {name}")
        try:
            if bw.chroms() != {CHROM: CHROM_LENGTH}:
                raise ValueError(f"Unexpected chromosome table for {name}")
            accumulate(
                base_summary_anchors(
                    bw, stored_tiles[index], bounds, by_sample[name], name
                )
            )
            for (_, start), actual in zip(cases, actual_cases, strict=True):
                accumulate(compare_window(bw, actual[index], start, name))
            for field in ("firstZero", "firstGap", "firstSignal"):
                example_key = (str(item["mark"]), field)
                position = by_sample[name].get(field)
                if position is None or example_key in exercised:
                    continue
                if (
                    not isinstance(position, int)
                    or not bounds[0] <= position < bounds[1]
                ):
                    raise ValueError(f"Invalid extraction example for {name}: {field}")
                start = window_start(position)
                actual = fw.read(
                    CHROM,
                    [start],
                    width=WINDOW,
                    tracks=[name],
                    dtype="float32",
                    n_jobs=workers,
                )[0, 0]
                accumulate(compare_window(bw, actual, start, name))
                targeted.append(
                    {
                        "sampleId": name,
                        "reason": field,
                        "position": position,
                        "start": start,
                    }
                )
                exercised.add(example_key)
        finally:
            bw.close()

    result: dict[str, Any] = {
        "tracks": len(names),
        "chromosomes": fw.chrom_sizes,
        "retainedBounds": list(bounds),
        "seed": SEED,
        "windowWidth": WINDOW,
        "observedMeanBinSize": BIN,
        "chunkCrcVerification": True,
        "typedMetadataValuesCompared": metadata_count,
        "commonWindows": [
            {"reason": reason, "start": start} for reason, start in cases
        ],
        "targetedWindows": targeted,
        **counters,
        "summaryLevels": levels,
        "summaryIndex": index_validation,
        "scope": (
            "All tracks at sampled raw windows and base-summary tiles; "
            "all stored summary bins."
        ),
        "rawFloat32Comparison": "Exact, including NaNs and measured zeros.",
        "meanTolerance": {"absolute": 1e-10, "relative": 1e-10},
        "summaryPyramidTolerance": {"absolute": 1e-12, "relative": 1e-12},
        "baseSummaryComparison": {
            "equality": "Exact float32 rounding of float64 sums; NaNs omitted.",
            "tilesPerTrack": [
                "first nonzero signal",
                "retained-span midpoint",
                "partial chromosome-end tile",
            ],
        },
    }
    work.mkdir(parents=True, exist_ok=True)
    destination = work / "validation.json"
    temporary = destination.with_name(destination.name + ".part")
    temporary.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    temporary.replace(destination)
    return result


def main() -> None:
    """Validate an existing full panel or the separate E12.5 pilot outputs."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    provenance = json.loads((RECIPE / "provenance.json").read_text(encoding="utf-8"))
    source = next(
        item for item in provenance["sources"] if item["id"] == "encode-histone-signals"
    )
    items = source["files"]
    bounds = (0, CHROM_LENGTH)
    if args.pilot:
        items = [item for item in items if item["stageDays"] == 12.5]
        bounds = (161_000_000, 166_000_000)
    output = args.output or RECIPE / ("work/pilot" if args.pilot else "output")
    work = RECIPE / ("work/pilot" if args.pilot else "work/full")
    if args.output:
        work = args.output
    from prepare import extraction_report

    reports = [extraction_report(item, work) for item in items]
    print(
        json.dumps(
            validate(items, output, bounds, reports, args.workers, work), indent=2
        )
    )


if __name__ == "__main__":
    main()
