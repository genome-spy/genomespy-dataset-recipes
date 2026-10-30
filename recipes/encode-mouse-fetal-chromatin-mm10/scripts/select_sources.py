#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0
# /// script
# requires-python = ">=3.12"
# dependencies = ["openpyxl==3.1.5"]
# ///
"""Resolve a balanced fetal histone panel and pin its ENCODE input files.

Run deliberately when selecting a new panel. Ordinary preparation uses the
accepted provenance manifest and does not repeat portal selection.
"""

from __future__ import annotations

import argparse
import base64
import hashlib
import json
import shutil
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

from openpyxl import load_workbook  # type: ignore[import-untyped]

RECIPE = Path(__file__).resolve().parents[1]
WORKBOOK_URL = (
    "https://authors.library.caltech.edu/records/bbq8c-fbs42/files/"
    "41586_2020_2093_MOESM8_ESM.xlsx?download=1"
)
WORKBOOK_SHA256 = "ec13bcfb7908efb140e97d81f9640068f1ae39eda7b147a5606c64c025f388f0"
WORKBOOK_BYTES = 30736
MARKS = (
    "H3K27ac",
    "H3K27me3",
    "H3K36me3",
    "H3K4me1",
    "H3K4me2",
    "H3K4me3",
    "H3K9ac",
    "H3K9me3",
)
TISSUES = ("Forebrain", "Heart", "Limb", "Liver")
STAGES = (11.5, 12.5, 13.5, 15.5)
SIGNAL_STEP = "/analysis-step-versions/histone-chip-signal-generation-step-v-1-0/"
USER_AGENT = "GenomeSpy dataset recipe encode-mouse-fetal-chromatin-mm10"


def atomic_json(path: Path, value: Any) -> None:
    """Write deterministic JSON without exposing an incomplete destination."""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".part")
    temporary.write_text(
        json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    temporary.replace(path)


def fetch(url: str) -> bytes:
    """Fetch small public metadata with bounded transient-error retries."""
    for attempt in range(5):
        try:
            request = Request(
                url,
                headers={"User-Agent": USER_AGENT, "Accept": "application/json"},
            )
            with urlopen(request, timeout=90) as response:
                return bytes(response.read())
        except (HTTPError, URLError, TimeoutError) as error:
            if isinstance(error, HTTPError) and error.code not in {
                408,
                429,
                500,
                502,
                503,
                504,
            }:
                raise
            if attempt == 4:
                raise
            time.sleep(2**attempt)
    raise RuntimeError("Unreachable retry state")


def workbook(source_recipe: Path | None) -> Path:
    """Reuse or download the exact supplementary source table."""
    destination = RECIPE / "download/supplements/MOESM8.xlsx"
    destination.parent.mkdir(parents=True, exist_ok=True)
    if not destination.exists():
        cached = (
            source_recipe / "download/supplements/MOESM8.xlsx"
            if source_recipe
            else None
        )
        if cached and cached.is_file():
            shutil.copyfile(cached, destination)
        else:
            data = fetch(WORKBOOK_URL)
            temporary = destination.with_suffix(".xlsx.part")
            temporary.write_bytes(data)
            temporary.replace(destination)
    data = destination.read_bytes()
    if (
        len(data) != WORKBOOK_BYTES
        or hashlib.sha256(data).hexdigest() != WORKBOOK_SHA256
    ):
        raise ValueError("Gorkin Supplementary Table 13 changed identity")
    return destination


def experiments(path: Path) -> list[dict[str, Any]]:
    """Select complete condition/mark combinations from Table 13."""
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        rows = iter(book.active.values)
        header = next(rows)
        if header != (
            "encode_experiment_accession",
            "assay",
            "target",
            "tissue",
            "stage",
        ):
            raise ValueError("Unexpected Table 13 columns")
        selected: dict[tuple[str, str, float], str] = {}
        for accession, assay, mark, tissue, stage in rows:
            if assay != "ChIP-seq" or mark not in MARKS:
                continue
            title = str(tissue).title()
            stage_text = str(stage).lower()
            if title not in TISSUES or stage_text not in {
                f"e{value}" for value in STAGES
            }:
                continue
            days = float(stage_text.removeprefix("e"))
            key = (str(mark), title, days)
            if key in selected:
                raise ValueError(f"Duplicate source experiment for {key}")
            selected[key] = str(accession)
        expected = {
            (mark, tissue, stage)
            for mark in MARKS
            for tissue in TISSUES
            for stage in STAGES
        }
        if set(selected) != expected:
            raise ValueError(
                f"Incomplete source panel: {sorted(expected - set(selected))}"
            )
        return [
            {
                "experiment": selected[(mark, tissue, stage)],
                "mark": mark,
                "tissue": tissue,
                "stageDays": stage,
                "stageLabel": f"E{stage}",
            }
            for mark in MARKS
            for tissue in TISSUES
            for stage in STAGES
        ]
    finally:
        book.close()


def experiment_metadata(accession: str, source_recipe: Path | None) -> dict[str, Any]:
    """Cache embedded experiment metadata without downloading signal files."""
    destination = RECIPE / "download/encode" / f"{accession}.json"
    if not destination.exists():
        cached = (
            source_recipe / "download/encode" / destination.name
            if source_recipe
            else None
        )
        if cached and cached.is_file():
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(cached, destination)
        else:
            value = json.loads(
                fetch(
                    f"https://www.encodeproject.org/experiments/{accession}/?format=json"
                )
            )
            atomic_json(destination, value)
    value = json.loads(destination.read_text(encoding="utf-8"))
    if value.get("accession") != accession or value.get("status") != "released":
        raise ValueError(f"Experiment {accession} is not the expected released record")
    return dict(value)


def audit_codes(value: dict[str, Any]) -> dict[str, list[str]]:
    """Retain experiment audit categories, including noncompliance, explicitly."""
    return {
        level: sorted({str(row["category"]) for row in rows})
        for level, rows in sorted(value.get("audit", {}).items())
        if rows
    }


def selected_files(
    condition: dict[str, Any], metadata: dict[str, Any]
) -> list[dict[str, Any]]:
    """Choose two genuine single-replicate signals from the pinned pipeline."""
    accession = condition["experiment"]
    if (
        metadata.get("assay_term_name") != "ChIP-seq"
        or metadata.get("target", {}).get("label") != condition["mark"]
        or metadata.get("biosample_ontology", {}).get("term_name")
        != condition["tissue"].lower()
    ):
        raise ValueError(f"Source condition does not match {accession}")
    candidates = [
        item
        for item in metadata["files"]
        if item.get("status") == "released"
        and item.get("file_format") == "bigWig"
        and item.get("assembly") == "mm10"
        and item.get("output_type") == "fold change over control"
        and item.get("analysis_step_version", {}).get("@id") == SIGNAL_STEP
        and item.get("biological_replicates") in ([1], [2])
        and not item.get("pseudo_replicates")
    ]
    files = []
    for replicate in (1, 2):
        matches = [
            item for item in candidates if item["biological_replicates"] == [replicate]
        ]
        if len(matches) != 1:
            raise ValueError(
                f"{accession} replicate {replicate}: expected one signal, "
                f"found {[item['accession'] for item in matches]}"
            )
        item = matches[0]
        biosamples = {
            row["library"]["biosample"]["accession"]
            for row in metadata["replicates"]
            if row.get("biological_replicate_number") == replicate
        }
        if len(biosamples) != 1:
            raise ValueError(
                f"Ambiguous biosample for {accession} replicate {replicate}"
            )
        for row in metadata["replicates"]:
            if row.get("biological_replicate_number") != replicate:
                continue
            biosample = row["library"]["biosample"]
            if (
                biosample.get("age_units") != "day"
                or float(biosample["age"]) != condition["stageDays"]
                or biosample.get("organism", {}).get("scientific_name")
                != "Mus musculus"
            ):
                raise ValueError(f"Unexpected age or organism for {accession}")
        cloud = item["cloud_metadata"]
        if (
            cloud["file_size"] != item["file_size"]
            or base64.b64decode(cloud["md5sum_base64"]).hex() != item["md5sum"]
        ):
            raise ValueError(f"Cloud identity mismatch for {item['accession']}")
        sample_id = (
            f"{condition['mark'].lower()}-{condition['tissue'].lower()}-"
            f"e{str(condition['stageDays']).replace('.', '-')}-rep{replicate}"
        )
        files.append(
            {
                "sampleId": sample_id,
                "rowLabel": (
                    f"{condition['mark']} {condition['tissue']} "
                    f"{condition['stageLabel']} R{replicate}"
                ),
                **condition,
                "biologicalReplicate": replicate,
                "technicalReplicate": ",".join(item.get("technical_replicates", [])),
                "biosample": next(iter(biosamples)),
                "accession": item["accession"],
                "fileSizeBytes": item["file_size"],
                "md5": item["md5sum"],
                "cloudUrl": cloud["url"],
                "outputType": item["output_type"],
                "analysisStepVersion": SIGNAL_STEP,
                "auditScope": "experiment",
                "audit": audit_codes(metadata),
            }
        )
    return files


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source-recipe",
        type=Path,
        help="Reuse a sibling recipe's cached workbook and ENCODE metadata",
    )
    parser.add_argument("--workers", type=int, default=4, choices=range(1, 5))
    parser.add_argument(
        "--replace-manifest",
        action="store_true",
        help="Explicitly replace accepted signal source selection",
    )
    args = parser.parse_args()
    provenance_path = RECIPE / "provenance.json"
    provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    if (
        any(
            item.get("id") == "encode-histone-signals" for item in provenance["sources"]
        )
        and not args.replace_manifest
    ):
        parser.error(
            "A signal manifest exists; use --replace-manifest "
            "after reviewing intended changes"
        )
    selected = experiments(workbook(args.source_recipe))

    def resolve(condition: dict[str, Any]) -> list[dict[str, Any]]:
        value = experiment_metadata(condition["experiment"], args.source_recipe)
        result = selected_files(condition, value)
        print(f"Resolved {condition['experiment']}: {len(result)} tracks", flush=True)
        return result

    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        files = [item for result in pool.map(resolve, selected) for item in result]
    if (
        len(files) != 256
        or len({item["accession"] for item in files}) != 256
        or len({item["sampleId"] for item in files}) != 256
    ):
        raise ValueError("Expected 256 unique track identities and ENCODE files")
    sources = [
        item
        for item in provenance["sources"]
        if item.get("id") not in {"encode-histone-signals", "gorkin-source-table"}
    ]
    sources[:0] = [
        {
            "id": "encode-histone-signals",
            "title": "Mouse fetal tissue histone fold-change-over-control signals",
            "provider": "ENCODE Consortium; Bing Ren laboratory",
            "assembly": "mm10",
            "selection": (
                "Four tissues, four stages, eight histone marks and two biological "
                "replicates, in mark/tissue/stage/replicate order; released mm10 "
                "fold-change-over-control BigWigs from "
                "histone-chip-signal-generation-step-v-1-0 only. Pooled and "
                "pseudoreplicate outputs are excluded. Experiment-level audit "
                "categories are disclosed for every selected file."
            ),
            "files": files,
        },
        {
            "id": "gorkin-source-table",
            "title": "Gorkin et al. Supplementary Table 13",
            "doi": "10.1038/s41586-020-2093-3",
            "url": WORKBOOK_URL,
            "localPath": "download/supplements/MOESM8.xlsx",
            "fileSizeBytes": WORKBOOK_BYTES,
            "sha256": WORKBOOK_SHA256,
        },
    ]
    provenance["sources"] = sources
    provenance["recipeId"] = RECIPE.name
    provenance["parameters"].update(
        {
            "tissues": list(TISSUES),
            "stageDays": list(STAGES),
            "marks": list(MARKS),
            "biologicalReplicates": [1, 2],
            "trackCount": 256,
            "trackOrder": ["mark", "tissue", "stageDays", "biologicalReplicate"],
        }
    )
    atomic_json(provenance_path, provenance)
    print(
        json.dumps(
            {
                "experiments": len(selected),
                "tracks": len(files),
                "wholeGenomeSourceBytes": sum(item["fileSizeBytes"] for item in files),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
