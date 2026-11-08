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
"""Prepare pinned chr1 signals and mm10 reference annotations for GenomeSpy."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import resource
import shutil
import struct
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from importlib.metadata import version
from itertools import product
from pathlib import Path
from typing import Any
from urllib.request import urlopen

import numpy as np  # type: ignore[import-not-found]
import pyBigWig  # type: ignore[import-not-found]

RECIPE = Path(__file__).resolve().parents[1]
CHROM = "chr1"
LENGTH = 195_471_971
WINDOW = 4_000_000
TILE = 16_384
GROUP = 8
ZOOMS = 4
FIGWIG_REVISION = "e900897b1965a6dd734172fa48ff82f711a795e1"
PILOT = (161_000_000, 166_000_000)
ANNOTATION_SOURCES = (
    "encode4-ccres",
    "ucsc-mm10-cytoband-ideo",
)
GENE_ANNOTATION = "gencodeGenes-mm10.tsv.gz"
FIELDS = [
    "sampleId",
    "rowLabel",
    "Sample.tissue",
    "Sample.stageDays",
    "Sample.stageLabel",
    "Assay.mark",
    "Assay.biologicalReplicate",
    "Assay.technicalReplicate",
    "Assay.biosample",
    "Assay.experiment",
    "Assay.fileAccession",
    "Assay.signal",
    "QC.auditWarningCount",
    "QC.auditNotCompliantCount",
]


def digest(path: Path) -> str:
    """Hash a file without allocating its contents."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def atomic_json(path: Path, value: Any) -> None:
    """Replace one JSON record after complete serialization."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".part")
    temporary.write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def fingerprint(path: Path) -> dict[str, Any]:
    """Describe a generated artifact by its relative path and content."""
    return {
        "path": str(path.relative_to(RECIPE)),
        "fileSizeBytes": path.stat().st_size,
        "sha256": digest(path),
    }


def check_fingerprint(path: Path, record: dict[str, Any]) -> None:
    """Refuse missing or modified generated files."""
    if (
        not path.is_file()
        or path.stat().st_size != record["fileSizeBytes"]
        or digest(path) != record["sha256"]
    ):
        raise ValueError(f"Artifact fingerprint mismatch: {path}")


def source(provenance: dict[str, Any], name: str) -> dict[str, Any]:
    """Find exactly one pinned input source."""
    matches = [s for s in provenance["sources"] if s["id"] == name]
    if len(matches) != 1:
        raise ValueError(f"Expected one pinned source: {name}")
    return matches[0]


def prepare_reference(item: dict[str, Any], verify_only: bool) -> Path:
    """Download a missing reference and check its pinned fingerprint."""
    path = RECIPE / item["localPath"]
    if path.exists() or verify_only:
        check_fingerprint(path, item)
        return path

    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".part")
    try:
        with urlopen(item["url"], timeout=60) as remote, temporary.open("wb") as handle:
            shutil.copyfileobj(remote, handle)
        check_fingerprint(temporary, item)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def check_gene_annotation(path: Path, source_sha256: str) -> None:
    """Verify the original TSV bytes regardless of the gzip encoder."""
    with gzip.open(path, "rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != source_sha256:
            raise ValueError(
                f"Gene annotation contents differ from the pinned TSV: {path}"
            )


def prepare_gene_annotation(provenance: dict[str, Any], verify_only: bool) -> Path:
    """Compress the pinned gene TSV, preferring Zopfli when installed."""
    item = source(provenance, "gencode-m25-genes")
    path = RECIPE / provenance["outputs"][GENE_ANNOTATION]["path"]
    if path.exists() or verify_only:
        check_gene_annotation(path, item["sha256"])
        return path

    input_path = prepare_reference(item, verify_only=False)
    zopfli = shutil.which("zopfli")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".part")
    try:
        with temporary.open("wb") as handle:
            if zopfli:
                subprocess.run(
                    [zopfli, "--gzip", "--i15", "-c", str(input_path)],
                    stdout=handle,
                    check=True,
                )
            else:
                with (
                    input_path.open("rb") as raw,
                    gzip.GzipFile(
                        filename="", mode="wb", fileobj=handle, compresslevel=9, mtime=0
                    ) as compressed,
                ):
                    shutil.copyfileobj(raw, compressed)
        check_gene_annotation(temporary, item["sha256"])
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return path


def prepare_annotations(provenance: dict[str, Any], verify_only: bool) -> list[Path]:
    """Prepare the three reference tracks and return their local paths."""
    return [
        *(
            prepare_reference(source(provenance, name), verify_only)
            for name in ANNOTATION_SOURCES
        ),
        prepare_gene_annotation(provenance, verify_only),
    ]


def metadata(item: dict[str, Any]) -> dict[str, Any]:
    """Keep numeric attributes typed and preserve accession strings."""
    audit = item.get("audit", {})
    return dict(
        zip(
            FIELDS,
            [
                item["sampleId"],
                item["rowLabel"],
                item["tissue"],
                float(item["stageDays"]),
                item["stageLabel"],
                item["mark"],
                int(item["biologicalReplicate"]),
                item.get("technicalReplicate", ""),
                item.get("biosample", ""),
                item["experiment"],
                item["accession"],
                "fold change over control",
                len(audit.get("WARNING", [])),
                len(audit.get("NOT_COMPLIANT", [])),
            ],
            strict=True,
        )
    )


def intervals(
    bw: Any, start: int, end: int, origin: int
) -> list[tuple[int, int, float]]:
    """Assign each crossing source interval to its first extraction window."""
    return [
        (max(a, start), min(b, LENGTH), v)
        for a, b, v in bw.intervals(CHROM, start, end) or ()
        if a >= start or start == origin
    ]


def scan(bw: Any, start: int, end: int) -> dict[str, Any]:
    """Fingerprint full-resolution records independently of BigWig compression."""
    checksum = hashlib.sha256()
    count = covered = zeros = 0
    previous = start
    minimum = maximum = None
    total = 0.0
    first_zero = first_gap = first_signal = None
    for a in range(start, end, WINDOW):
        for left, right, value in intervals(bw, a, min(a + WINDOW, end), start):
            right = min(right, end)
            if not (
                previous <= left < right <= end and math.isfinite(value) and value >= 0
            ):
                raise ValueError("Unsorted, overlapping or invalid signal interval")
            if left > previous and first_gap is None:
                first_gap = previous
            width = right - left
            checksum.update(struct.pack("<IIf", left, right, value))
            count += 1
            covered += width
            zeros += width if value == 0 else 0
            total += value * width
            minimum = value if minimum is None else min(minimum, value)
            maximum = value if maximum is None else max(maximum, value)
            if value == 0 and first_zero is None:
                first_zero = left
            if value != 0 and first_signal is None:
                first_signal = left
            previous = right
    if previous < end and first_gap is None:
        first_gap = previous
    return {
        "intervalSha256": checksum.hexdigest(),
        "intervalCount": count,
        "coveredBases": covered,
        "missingBases": end - start - covered,
        "zeroBases": zeros,
        "sum": total,
        "min": minimum,
        "max": maximum,
        "firstZero": first_zero,
        "firstGap": first_gap,
        "firstSignal": first_signal,
    }


def extraction_selection(
    item: dict[str, Any], bounds: tuple[int, int]
) -> dict[str, Any]:
    """Identify the exact source and transformation used by one extraction."""
    return {
        "accession": item["accession"],
        "sourceMd5": item["md5"],
        "chrom": CHROM,
        "start": bounds[0],
        "end": bounds[1],
        "chromosomeLength": LENGTH,
        "pyBigWigVersion": pyBigWig.__version__,
    }


def extraction_paths(
    item: dict[str, Any], work: Path, replace: bool = False
) -> tuple[Path, Path]:
    """Reuse legacy extracts in place; create new intermediates under work/."""
    name = item["sampleId"]
    directory = work
    if (
        work == RECIPE / "work/full"
        and not replace
        and not (work / "bigwigs" / f"{name}.bigWig").exists()
        and (RECIPE / "output/bigwigs" / f"{name}.bigWig").is_file()
    ):
        directory = RECIPE / "output"
    return (
        directory / "bigwigs" / f"{name}.bigWig",
        directory / "extraction" / f"{name}.json",
    )


def extraction_report(item: dict[str, Any], work: Path) -> dict[str, Any]:
    """Load a cached extraction report and bind it to the selected local file."""
    path, state = extraction_paths(item, work)
    report: dict[str, Any] = json.loads(state.read_text(encoding="utf-8"))
    if report["artifact"]["path"] != str(path.relative_to(RECIPE)):
        raise ValueError(f"Extraction report path changed: {state}")
    return report


def extract(
    item: dict[str, Any], work: Path, bounds: tuple[int, int], replace: bool
) -> dict[str, Any]:
    """Extract by byte ranges, resuming only completed and verified tracks."""
    name = item["sampleId"]
    path, state = extraction_paths(item, work, replace)
    signature = extraction_selection(item, bounds)
    if path.exists() and not replace:
        if not state.is_file():
            raise ValueError(f"Unverified existing file: {path}; use --replace")
        report = extraction_report(item, work)
        if report["selection"] != signature:
            raise ValueError(f"Changed extraction selection: {path}; use --replace")
        check_fingerprint(path, report["artifact"])
        return report
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".part")
    temporary.unlink(missing_ok=True)
    remote = pyBigWig.open(item["cloudUrl"])
    if remote is None or remote.chroms(CHROM) != LENGTH:
        if remote is not None:
            remote.close()
        raise ValueError(f"Wrong chromosome size: {item['accession']}")
    writer = pyBigWig.open(str(temporary), "w")
    started = time.perf_counter()
    checksum = hashlib.sha256()
    record_count = 0
    try:
        writer.addHeader([(CHROM, LENGTH)])
        for a in range(bounds[0], bounds[1], WINDOW):
            b = min(a + WINDOW, bounds[1])
            for attempt in range(4):
                try:
                    rows = intervals(remote, a, b, bounds[0])
                    break
                except RuntimeError:
                    if attempt == 3:
                        raise
                    remote.close()
                    time.sleep(2**attempt)
                    remote = pyBigWig.open(item["cloudUrl"])
                    if remote is None or remote.chroms(CHROM) != LENGTH:
                        raise ValueError("Remote chromosome changed during retry")
            rows = [(x, min(y, bounds[1]), v) for x, y, v in rows]
            if any(
                not math.isfinite(v) or v < 0 or not 0 <= x < y <= LENGTH
                for x, y, v in rows
            ):
                raise ValueError(f"Invalid source interval: {item['accession']}")
            for x, y, value in rows:
                checksum.update(struct.pack("<IIf", x, y, value))
            record_count += len(rows)
            if rows:
                writer.addEntries(
                    [CHROM] * len(rows),
                    [x for x, _, _ in rows],
                    ends=[y for _, y, _ in rows],
                    values=[v for _, _, v in rows],
                )
    finally:
        writer.close()
        remote.close()
    local = pyBigWig.open(str(temporary))
    try:
        observed = scan(local, *bounds)
    finally:
        local.close()
    if observed["intervalCount"] == 0:
        raise ValueError(f"No source signal intervals in the selected region: {name}")
    if (
        observed["intervalSha256"] != checksum.hexdigest()
        or observed["intervalCount"] != record_count
    ):
        raise ValueError(f"Extracted intervals differ: {name}")
    artifact = fingerprint(temporary)
    artifact["path"] = str(path.relative_to(RECIPE))
    report = {
        "selection": signature,
        "artifact": artifact,
        "records": observed,
        "durationSeconds": time.perf_counter() - started,
        "sourceIdentity": "ENCODE metadata MD5; full source bytes not downloaded",
    }
    atomic_json(state, report)
    temporary.replace(path)
    print(f"Extracted {name}: {path.stat().st_size / 1e6:.1f} MB", flush=True)
    return report


def convert(
    items: list[dict[str, Any]],
    reports: list[dict[str, Any]],
    output: Path,
    work: Path,
    workers: int,
    replace: bool,
) -> dict[str, Any]:
    """Stream groups through the pinned converter with typed metadata."""
    from figwig.bw2fw import _convert  # type: ignore[import-not-found]

    path = output / "chromatin.fw"
    state = work / "conversion.json"
    existing_state = state if state.exists() else output / "conversion.json"
    tracks = [
        {
            "name": s["sampleId"],
            "dtype": "float32",
            **metadata(s),
            "tissue": s["tissue"],
            "stage": s["stageLabel"],
            "mark": s["mark"],
            "biologicalReplicate": s["biologicalReplicate"],
            "encodeFileAccession": s["accession"],
        }
        for s in items
    ]
    selection = {
        "tracks": tracks,
        "tile": TILE,
        "groups": GROUP,
        "zooms": ZOOMS,
        "missing": "nan",
        "level": 6,
        "summaryIndex": True,
        "figwigRevision": FIGWIG_REVISION,
        "inputSha256": [report["artifact"]["sha256"] for report in reports],
    }
    if path.exists() and not replace:
        if not existing_state.exists():
            raise ValueError("Existing Figwig lacks conversion record; use --replace")
        report = json.loads(existing_state.read_text(encoding="utf-8"))
        if report["selection"] != selection:
            raise ValueError("Figwig inputs changed; use --replace")
        check_fingerprint(path, report["artifact"])
        return report
    temporary = path.with_name(path.name + ".part")
    temporary.unlink(missing_ok=True)
    started = time.perf_counter()
    print(f"Converting {len(items)} tracks to Figwig", flush=True)
    _convert(
        [RECIPE / report["artifact"]["path"] for report in reports],
        temporary,
        tracks,
        [(CHROM, LENGTH)],
        genome="mm10",
        tile=TILE,
        groups=GROUP,
        zooms=ZOOMS,
        level=6,
        missing=math.nan,
        n_jobs=workers,
        summary_index=True,
    )
    temporary.replace(path)
    report = {
        "selection": selection,
        "artifact": fingerprint(path),
        "durationSeconds": time.perf_counter() - started,
        "peakResidentBytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        * (1 if sys.platform == "darwin" else 1024),
    }
    atomic_json(state, report)
    return report


def main() -> None:
    """Run one reproducible workflow or verify accepted outputs offline."""
    from validate import validate

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    parser.add_argument("--verify-only", action="store_true")
    parser.add_argument(
        "--annotations-only",
        action="store_true",
        help="Prepare or verify mm10 references without reading the signal panel",
    )
    parser.add_argument("--replace", action="store_true")
    parser.add_argument(
        "--rebuild-figwig",
        action="store_true",
        help="Rebuild the Figwig while reusing verified BigWig extracts",
    )
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    if not 1 <= args.workers <= 16:
        parser.error("--workers must be between 1 and 16")
    if args.annotations_only and (args.pilot or args.replace or args.rebuild_figwig):
        parser.error("--annotations-only cannot modify the signal panel")
    compute_workers = min(args.workers, os.cpu_count() or 1)
    os.environ.setdefault("NUMBA_CACHE_DIR", str(RECIPE / "work/numba-cache"))
    provenance = json.loads((RECIPE / "provenance.json").read_text(encoding="utf-8"))
    annotations = (
        [] if args.pilot else prepare_annotations(provenance, args.verify_only)
    )
    if args.annotations_only:
        print(
            json.dumps(
                {"annotations": [fingerprint(path) for path in annotations]}, indent=2
            ),
            flush=True,
        )
        return

    items = source(provenance, "encode-histone-signals")["files"]
    if len(items) != 256 or len({s["sampleId"] for s in items}) != 256:
        raise ValueError("Expected exactly 256 unique pinned tracks")
    if len({s["accession"] for s in items}) != 256:
        raise ValueError("Repeated source files in the signal panel")
    parameters = provenance["parameters"]
    expected = list(
        product(
            parameters["marks"],
            parameters["tissues"],
            parameters["stageDays"],
            parameters["biologicalReplicates"],
        )
    )
    actual = [
        (s["mark"], s["tissue"], s["stageDays"], s["biologicalReplicate"])
        for s in items
    ]
    if actual != expected:
        raise ValueError(
            "Panel must use the complete mark/tissue/stage/replicate order"
        )
    if args.pilot:
        items = [s for s in items if float(s["stageDays"]) == 12.5]
    output = RECIPE / ("work/pilot" if args.pilot else "output")
    work = RECIPE / ("work/pilot" if args.pilot else "work/full")
    bounds = PILOT if args.pilot else (0, LENGTH)
    output.mkdir(parents=True, exist_ok=True)
    work.mkdir(parents=True, exist_ok=True)
    if args.verify_only:
        reports = [extraction_report(item, work) for item in items]
        for item, report in zip(items, reports, strict=True):
            path = RECIPE / report["artifact"]["path"]
            if report["selection"] != extraction_selection(item, bounds):
                raise ValueError(f"Extraction source or parameters changed: {path}")
            # The hash binds every record to the complete check during extraction.
            check_fingerprint(path, report["artifact"])
        state = work / "conversion.json"
        if not state.exists():
            state = output / "conversion.json"
        conversion = json.loads(state.read_text(encoding="utf-8"))
        input_hashes = [r["artifact"]["sha256"] for r in reports]
        if conversion["selection"]["inputSha256"] != input_hashes:
            raise ValueError(
                "Figwig conversion does not match the current BigWig inputs"
            )
        if (
            conversion["selection"].get("summaryIndex") is not True
            or conversion["selection"].get("figwigRevision") != FIGWIG_REVISION
        ):
            raise ValueError("Figwig writer changed; use --rebuild-figwig")
        check_fingerprint(output / "chromatin.fw", conversion["artifact"])
        if not args.pilot:
            for name, entry in provenance["outputs"].items():
                if name != GENE_ANNOTATION and "sha256" in entry:
                    check_fingerprint(RECIPE / entry["path"], entry)
    else:
        if shutil.disk_usage(output).free < (2 if args.pilot else 20) * 1024**3:
            raise ValueError("Insufficient free disk space for conversion")
        reports_by_name = {}
        # pyBigWig holds the GIL during remote reads; use one process per file.
        with ProcessPoolExecutor(args.workers) as pool:
            pending = {
                pool.submit(extract, s, work, bounds, args.replace): s["sampleId"]
                for s in items
            }
            for future in as_completed(pending):
                reports_by_name[pending[future]] = future.result()
        reports = [reports_by_name[s["sampleId"]] for s in items]
        convert(
            items,
            reports,
            output,
            work,
            compute_workers,
            args.replace or args.rebuild_figwig,
        )
    validation = validate(items, output, bounds, reports, compute_workers, work)
    if not args.pilot and args.verify_only:
        provenance["validation"] = validation
        atomic_json(RECIPE / "provenance.json", provenance)
    if not args.pilot and not args.verify_only:
        # A local gzip fallback can encode the same TSV with different bytes.
        artifacts = [
            fingerprint(output / "chromatin.fw"),
            *(provenance["outputs"][path.name] for path in annotations),
        ]
        provenance["outputs"] = {Path(v["path"]).name: v for v in artifacts}
        provenance["validation"] = validation
        provenance["tools"] = {
            "python": sys.version.split()[0],
            "figwig": version("figwig"),
            "figwigRepository": "https://github.com/jmschrei/figwig",
            "figwigRevision": FIGWIG_REVISION,
            "pyBigWig": pyBigWig.__version__,
            "numpy": np.__version__,
        }
        provenance["distribution"] = {
            "baseUrl": (
                f"https://data.genomespy.app/datasets/{RECIPE.name}/"
                f"{provenance['releaseId']}/"
            ),
            "artifacts": {
                v["path"]: {k: v[k] for k in ("fileSizeBytes", "sha256")}
                for v in artifacts
            },
        }
        atomic_json(RECIPE / "provenance.json", provenance)
    print(
        json.dumps(
            {
                "pilot": args.pilot,
                "validation": validation,
                "figwig": fingerprint(output / "chromatin.fw"),
            },
            indent=2,
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
