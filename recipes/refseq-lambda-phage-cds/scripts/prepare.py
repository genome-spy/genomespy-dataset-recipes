#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0

# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///

"""Extract the pinned lambda phage RefSeq CDS annotations for GenomeSpy."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from typing import Any, Literal, TypedDict, cast
from urllib.request import Request, urlopen

RECIPE_ID = "refseq-lambda-phage-cds"
ACCESSION = "NC_001416.1"
GENOME_LENGTH = 48_502
OUTPUT_NAME = "lambda-cds.json"


class CodingSequence(TypedDict):
    """One contiguous CDS, using zero-based, half-open genomic coordinates."""

    chrom: str
    start: int
    end: int
    strand: Literal["+", "-"]
    gene: str
    product: str
    locusTag: str
    proteinId: str


def parse_cds(source: str) -> list[CodingSequence]:
    """Read this accession's simple CDS locations and quoted qualifiers."""

    locus = re.search(r"(?m)^LOCUS\s+NC_001416\s+(\d+)\s+bp\b", source)
    version = re.search(r"(?m)^VERSION\s+(\S+)", source)
    if (
        locus is None
        or int(locus[1]) != GENOME_LENGTH
        or version is None
        or version[1] != ACCESSION
    ):
        raise ValueError("Expected the 48,502 bp NC_001416.1 reference record")

    features = source.split("FEATURES             Location/Qualifiers\n", 1)[1]
    features = features.split("\nORIGIN", 1)[0]
    rows: list[CodingSequence] = []

    for feature in re.split(r"(?m)(?=^     \S)", features):
        if not feature.startswith("     CDS "):
            continue

        location = feature.splitlines()[0].strip().split(maxsplit=1)[1]
        span = re.fullmatch(r"(complement\()?([0-9]+)\.\.([0-9]+)(\))?", location)
        # Compound and partial locations need a different output contract.
        if span is None or bool(span[1]) != bool(span[4]):
            raise ValueError("Unsupported CDS location: " + location)

        qualifiers = {
            key: " ".join(value.split())
            for key, value in re.findall(r'/([a-z_]+)="([^"]*)"', feature)
        }
        required = {"product", "locus_tag", "protein_id"}
        if missing := required.difference(qualifiers):
            raise ValueError("Missing CDS qualifiers: " + ", ".join(sorted(missing)))

        rows.append(
            CodingSequence(
                chrom=ACCESSION,
                start=int(span[2]) - 1,
                end=int(span[3]),
                strand="-" if span[1] else "+",
                gene=qualifiers.get("gene", ""),
                product=qualifiers["product"],
                locusTag=qualifiers["locus_tag"],
                proteinId=qualifiers["protein_id"],
            )
        )

    return sorted(rows, key=lambda row: (row["start"], row["end"], row["locusTag"]))


def validate_rows(rows: list[CodingSequence]) -> dict[str, Any]:
    """Validate the field contract and summarize accepted biological features."""

    if not isinstance(rows, list) or not rows:
        raise ValueError("Expected a nonempty array of CDS records")
    for row in rows:
        if not isinstance(row, dict) or set(row) != set(CodingSequence.__annotations__):
            raise ValueError("Unexpected CDS fields")
        if any(
            not isinstance(row.get(field), str)
            for field in ("chrom", "strand", "gene", "product", "locusTag", "proteinId")
        ):
            raise ValueError("CDS metadata must be strings")
        if row["chrom"] != ACCESSION or row["strand"] not in {"+", "-"}:
            raise ValueError("Unexpected reference sequence or strand")
        if (
            type(row["start"]) is not int
            or type(row["end"]) is not int
            or not 0 <= row["start"] < row["end"] <= GENOME_LENGTH
        ):
            raise ValueError("Invalid half-open CDS interval")
        if not all((row["product"], row["locusTag"], row["proteinId"])):
            raise ValueError("Missing required CDS annotation")

    if rows != sorted(
        rows, key=lambda row: (row["start"], row["end"], row["locusTag"])
    ):
        raise ValueError("CDS records must be sorted by start, end, and locus tag")
    if len({row["locusTag"] for row in rows}) != len(rows):
        raise ValueError("Duplicate CDS locus tags")

    genes = {row["gene"]: row for row in rows if row["gene"]}
    if not {"G", "T", "H"}.issubset(genes):
        raise ValueError("Missing representative overlapping tail genes")

    return {
        "recordCount": len(rows),
        "uniqueLocusTags": len({row["locusTag"] for row in rows}),
        "strandCounts": dict(sorted(Counter(row["strand"] for row in rows).items())),
        "missingGeneSymbols": sum(not row["gene"] for row in rows),
        "overlapBases": {
            "G/T": genes["G"]["end"] - genes["T"]["start"],
            "T/H": genes["T"]["end"] - genes["H"]["start"],
        },
    }


def check_identity(payload: bytes, expected: dict[str, Any], label: str) -> None:
    """Reject input or output bytes that differ from the accepted release."""

    if len(payload) != expected["fileSizeBytes"]:
        raise ValueError(label + ": byte size differs from provenance")
    if hashlib.sha256(payload).hexdigest() != expected["sha256"]:
        raise ValueError(label + ": SHA-256 differs from provenance")


def atomic_write(path: Path, payload: bytes) -> None:
    """Publish a complete local artifact without leaving a partial destination."""

    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".part")
    try:
        temporary.write_bytes(payload)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def main() -> None:
    """Prepare pinned outputs, or verify an existing output without networking."""

    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--source", type=Path, help="Use a local copy of the pinned input"
    )
    mode.add_argument(
        "--verify-only", action="store_true", help="Verify existing output"
    )
    args = parser.parse_args()

    recipe = Path(__file__).resolve().parents[1]
    provenance = json.loads((recipe / "provenance.json").read_text(encoding="utf-8"))
    if provenance["recipeId"] != RECIPE_ID:
        raise ValueError("Recipe ID differs from provenance")
    source = provenance["sources"][0]
    expected = provenance["outputs"]["codingSequences"]
    output = recipe / "output" / OUTPUT_NAME

    if args.verify_only:
        payload = output.read_bytes()
        rows = cast(list[CodingSequence], json.loads(payload))
    else:
        cache = recipe / "download" / source["filename"]
        if args.source is not None:
            raw = args.source.read_bytes()
        elif cache.exists():
            raw = cache.read_bytes()
        else:
            request = Request(
                source["url"], headers={"User-Agent": "GenomeSpy " + RECIPE_ID}
            )
            with urlopen(request, timeout=30) as response:
                raw = response.read()

        check_identity(raw, source, "GenBank input")
        atomic_write(cache, raw)
        rows = parse_cds(raw.decode("utf-8"))
        payload = (json.dumps(rows, indent=2) + "\n").encode("utf-8")

    stats = validate_rows(rows)
    if stats != provenance["validation"]:
        raise ValueError("CDS validation summary differs from the accepted release")
    check_identity(payload, expected, "CDS output")
    if not args.verify_only:
        atomic_write(output, payload)
    print(f"{'Verified' if args.verify_only else 'Prepared'} {len(rows)} CDS records")


if __name__ == "__main__":
    main()
