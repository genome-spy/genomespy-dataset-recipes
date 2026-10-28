#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
# /// script
# requires-python = ">=3.12"
# dependencies = ["figwig==0.2.0", "pybigwig==0.3.25", "numpy==2.5.1"]
# ///
"""Locally convert the existing regional BigWigs without changing v4 artifacts."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import resource
import sys
import time
from pathlib import Path
from typing import Any

from figwig import BigWigReader, FigWigReader  # type: ignore[import-not-found]
from figwig.bw2fw import _convert  # type: ignore[import-not-found]

RECIPE = Path(__file__).resolve().parents[1]
INTEGER_FIELDS = {"H3K27ac.biologicalReplicate", "RNA-seq.provenance.replicateCount"}
NUMERIC_FIELDS = (
    INTEGER_FIELDS
    | {"Sample.stageDays"}
    | {
        f"RNA-seq.{prefix}{gene}"
        for prefix in ("", "log2Abundance.", "meanTpm.")
        for gene in (
            "Ascl1",
            "Ckb",
            "Foxg1",
            "Tnnt2",
            "Nkx2-5",
            "Hand2",
            "Prrx1",
            "Myog",
        )
    }
)


def sample_metadata(sample: dict[str, str]) -> dict[str, str | int | float]:
    """Type declared measurements; keep identifiers and technical runs as text."""
    assert len(NUMERIC_FIELDS) == 27 and NUMERIC_FIELDS <= sample.keys()
    metadata: dict[str, str | int | float] = {}
    for field, value in sample.items():
        if field in INTEGER_FIELDS:
            metadata[field] = int(value)
        elif field in NUMERIC_FIELDS:
            number = float(value)
            assert math.isfinite(number)
            metadata[field] = number
        else:
            metadata[field] = value
    return metadata


def prepare(count: int, groups: int, threads: int, name: str, replace: bool) -> None:
    """Create one deterministic panel with complete sample metadata."""
    with (RECIPE / "output/samples.tsv").open() as stream:
        samples = list(csv.DictReader(stream, delimiter="\t"))[:count]
    assert len(samples) == count and len({s["sampleId"] for s in samples}) == count
    out = RECIPE / "output/figwig"
    out.mkdir(exist_ok=True)
    output = out / (name + ".fw")
    if output.exists() and not replace:
        raise FileExistsError(f"{output} exists; use --replace to regenerate it")
    metadata = out / (name + "-tracks.json")
    filenames = [
        RECIPE / "output/bigwigs" / (s["sampleId"] + ".bigWig") for s in samples
    ]
    assert all(path.is_file() for path in filenames)
    tracks = [
        {
            "name": sample["sampleId"],
            **sample_metadata(sample),
            "tissue": sample["Sample.tissue"],
            "stage": sample["Sample.stageLabel"],
            "biologicalReplicate": int(sample["H3K27ac.biologicalReplicate"]),
            "encodeFileAccession": sample["H3K27ac.fileAccession"],
        }
        for sample in samples
    ]
    metadata.write_text(json.dumps(tracks, indent=2, allow_nan=False) + "\n")
    readers = [BigWigReader(path) for path in filenames]
    chrom_sizes = readers[0].chrom_sizes
    assert all(reader.chrom_sizes == chrom_sizes for reader in readers)

    started = time.perf_counter()
    # Figwig 0.2.0's CLI helper accepts typed records, unlike its string-only TSV input.
    _convert(
        filenames,
        output,
        tracks,
        list(chrom_sizes.items()),
        genome="mm10",
        tile=16384,
        groups=groups,
        zooms=4,
        missing=math.nan,
        n_jobs=threads,
    )
    duration = time.perf_counter() - started
    reader = FigWigReader(output)
    assert [t["name"] for t in reader.tracks] == [s["sampleId"] for s in samples]
    for sample, track in zip(samples, reader.tracks, strict=True):
        expected = sample_metadata(sample)
        assert all(
            type(track[field]) is type(value) and track[field] == value
            for field, value in expected.items()
        )
    report: dict[str, Any] = {
        "figwigVersion": "0.2.0",
        "count": count,
        "groups": groups,
        "threads": threads,
        "tile": 16384,
        "zooms": 4,
        "missing": "nan",
        "durationSeconds": duration,
        "peakResidentBytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == "darwin" else 1024),
        "fileSizeBytes": output.stat().st_size,
        "inputSizeBytes": sum(p.stat().st_size for p in filenames),
        "chromosomes": reader.chrom_sizes,
        "tracks": reader.tracks,
        "sampleMetadata": {
            "source": "output/samples.tsv",
            "sha256": hashlib.sha256(
                (RECIPE / "output/samples.tsv").read_bytes()
            ).hexdigest(),
            "columns": list(samples[0]),
            "fieldTypes": {
                field: "number" if field in NUMERIC_FIELDS else "string"
                for field in samples[0]
            },
            "numericColumnCount": len(NUMERIC_FIELDS),
        },
        "conversionHelper": "figwig.bw2fw._convert",
        "metadata": str(metadata.relative_to(RECIPE)),
        "inputs": [str(filename.relative_to(RECIPE)) for filename in filenames],
    }
    (out / (name + "-conversion.json")).write_text(
        json.dumps(report, indent=2, default=str) + "\n"
    )
    print(
        json.dumps(
            {k: v for k, v in report.items() if k not in {"tracks", "inputs"}},
            indent=2,
        )
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=24)
    parser.add_argument("--groups", type=int, default=8)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--name", default="h3k27ac")
    parser.add_argument(
        "--replace",
        action="store_true",
        help="Regenerate an existing local Figwig file",
    )
    args = parser.parse_args()
    assert 1 <= args.count <= 24 and args.groups >= 1
    os.environ.setdefault("NUMBA_CACHE_DIR", str(RECIPE / "work/figwig-numba-cache"))
    prepare(args.count, args.groups, args.threads, args.name, args.replace)


if __name__ == "__main__":
    main()
