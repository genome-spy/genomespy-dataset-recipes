#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
# /// script
# requires-python = ">=3.12"
# dependencies = [
#   "figwig @ git+https://github.com/jmschrei/figwig.git@e900897b1965a6dd734172fa48ff82f711a795e1",
#   "numpy==2.5.4",
# ]
# ///
"""Create a local indexed sibling, retaining the accepted raw signal chunks."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import struct
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
from figwig import FigWigReader, FigWigWriter  # type: ignore[import-not-found]

RECIPE = Path(__file__).resolve().parents[1]
WRITER = "e900897b1965a6dd734172fa48ff82f711a795e1"


def fingerprint(path: Path) -> dict[str, Any]:
    """Bind a local artifact to its complete bytes."""
    with path.open("rb") as handle:
        checksum = hashlib.file_digest(handle, "sha256").hexdigest()
    return {
        "path": str(path.relative_to(RECIPE)),
        "fileSizeBytes": path.stat().st_size,
        "sha256": checksum,
    }


def main() -> None:
    """Copy once, then check metadata, every summary and representative raw bases."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    os.environ.setdefault("NUMBA_CACHE_DIR", str(RECIPE / "work/numba-cache"))
    source = RECIPE / "output/chromatin.fw"
    target = RECIPE / "output/chromatin-indexed.fw"
    accepted = json.loads((RECIPE / "provenance.json").read_text(encoding="utf-8"))
    original = fingerprint(source)
    if original != accepted["outputs"]["chromatin.fw"]:
        raise ValueError("Original Figwig differs from accepted provenance")
    before = source.stat()
    reader = FigWigReader(source, verify=True)
    if not args.verify_only:
        if target.exists():
            raise FileExistsError(f"Refusing to replace {target}; use --verify-only")
        with FigWigWriter(
            target,
            reader.chrom_sizes,
            [],
            genome=reader.genome,
            attributes=reader.attributes,
            tile=reader.tile,
            order=reader.order,
            level=6,
            zooms=len(reader.zooms),
            summary_index=True,
        ) as writer:
            writer.add_file(source)
    indexed = FigWigReader(target, verify=True)
    for field in ("chrom_sizes", "tracks", "tile", "order", "zooms", "attributes"):
        if getattr(reader, field) != getattr(indexed, field):
            raise ValueError(f"Changed {field}")
    np.testing.assert_array_equal(reader.stats, indexed.stats)
    summary_values = 0
    for level in range(len(reader.zooms) + 1):
        original_sums = reader.tile_sums(level=level)
        np.testing.assert_array_equal(original_sums, indexed.tile_sums(level=level))
        summary_values += original_sums.size
    starts = [0, 80_000_000, 162_000_000, 195_469_923]
    raw = reader.read(["chr1"] * len(starts), starts, 2048)
    np.testing.assert_array_equal(
        raw, indexed.read(["chr1"] * len(starts), starts, 2048)
    )
    # File metadata is small; the locator itself must be present, not just the flag.
    with target.open("rb") as handle:
        header = handle.read(128)
    metadata_at, metadata_size = struct.unpack_from("<QQ", header, 64)
    with target.open("rb") as handle:
        handle.seek(metadata_at)
        metadata = json.loads(handle.read(metadata_size))
    locator = metadata.get("org.figwig.summary-restarts")
    if not locator or locator["version"] != 2:
        raise ValueError("No current summary index was emitted")
    after = source.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError("Original changed during preparation")
    report = {
        "source": original,
        "output": fingerprint(target),
        "writerRevision": WRITER,
        "python": platform.python_version(),
        "numpy": np.__version__,
        "parameters": {"summaryIndex": True, "profile": 2, "decodedWindowBytes": 32768},
        "validation": {
            "metadataAndStatisticsIdentical": True,
            "allSummaryValuesIdentical": int(summary_values),
            "rawValuesIdentical": int(raw.size),
            "rawWindowStarts": starts,
            "rawWindowBases": 2048,
            "indexLocator": locator,
            "originalUnmodified": True,
        },
    }
    report_path = RECIPE / "work/summary-index-comparison.json"
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2), flush=True)


if __name__ == "__main__":
    main()
