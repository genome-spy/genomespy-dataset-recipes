#!/usr/bin/env python3
# SPDX-License-Identifier: CC0-1.0

# /// script
# requires-python = ">=3.12"
# dependencies = []
# ///

"""Write human–mouse BEDPE by pairing Ensembl Compara intervals by region ID."""

import gzip
import hashlib
import json
import shutil
from collections.abc import Iterator
from pathlib import Path
from typing import Any, NamedTuple
from urllib.request import urlopen

ROOT = Path(__file__).resolve().parents[1]
RECORD = json.loads((ROOT / "provenance.json").read_text(encoding="utf-8"))
HUMAN = RECORD["parameters"]["humanGenomeDbId"]


def fetch(source: dict[str, Any]) -> Path:
    """Check the compressed table bytes before using either cached or new files."""
    folder = ROOT / "download" / str(source["release"])
    folder.mkdir(parents=True, exist_ok=True)
    for name, digest in source["sha256"].items():
        path = folder / name
        candidate = path if path.exists() else path.with_suffix(".part")
        if candidate != path:
            with urlopen(source["baseUrl"] + name, timeout=120) as response:
                with candidate.open("wb") as target:
                    shutil.copyfileobj(response, target)
        with candidate.open("rb") as handle:
            if hashlib.file_digest(handle, "sha256").hexdigest() != digest:
                raise ValueError(f"Unexpected SHA-256 for {candidate}")
        if candidate != path:
            candidate.replace(path)
    return folder


def rows(folder: Path, table: str) -> Iterator[list[str]]:
    """Read the tab-separated MySQL dump in its declared character set."""
    with gzip.open(folder / f"{table}.txt.gz", "rt", encoding="latin-1") as handle:
        for line in handle:
            yield line.rstrip("\n").split("\t")


def check_analysis(folder: Path, source: dict[str, Any]) -> None:
    """Resolve the selected analysis back to its method and two assemblies."""
    params = RECORD["parameters"]
    mlss = source["methodLinkSpeciesSetId"]
    (analysis,) = (
        r for r in rows(folder, "method_link_species_set") if int(r[0]) == mlss
    )
    method, species = map(int, analysis[1:3])
    methods = {int(r[0]): r[1] for r in rows(folder, "method_link")}
    if (
        method != params["methodLinkId"]
        or methods[method] != params["method"]
        or species != source["speciesSetId"]
        or analysis[4] != "ensembl"
    ):
        raise ValueError(f"Unexpected Compara analysis {mlss}")

    ids = {int(g) for s, g in rows(folder, "species_set") if int(s) == species}
    genomes = {int(r[0]): r[2:4] for r in rows(folder, "genome_db") if int(r[0]) in ids}
    if genomes != {
        HUMAN: ["homo_sapiens", params["humanAssembly"]],
        source["mouseGenomeDbId"]: ["mus_musculus", source["mouseAssembly"]],
    }:
        raise ValueError(f"Unexpected species set {species}")


class Interval(NamedTuple):
    chrom: str
    start: int
    end: int
    strand: str


def extract(folder: Path, source: dict[str, Any]) -> bytes:
    mlss = source["methodLinkSpeciesSetId"]
    regions: dict[int, list[tuple[str, int, int, int]]] = {
        int(key): []
        for key, link in rows(folder, "synteny_region")
        if int(link) == mlss
    }
    for region_id, frag, start, end, direction in rows(folder, "dnafrag_region"):
        key = int(region_id)
        if key in regions:
            regions[key].append((frag, int(start) - 1, int(end), int(direction)))

    # Stream the large all-species dictionary until every referenced fragment is known.
    needed = {frag for pair in regions.values() for frag, *_ in pair}
    fragments = {}
    for row in rows(folder, "dnafrag"):
        if row[0] in needed:
            fragments[row[0]] = row
            if len(fragments) == len(needed):
                break

    blocks = []
    for key, pair in regions.items():
        if len(pair) != 2:
            raise ValueError(f"Expected two intervals for region {key}")
        sides = {}
        for frag, left, right, strand in pair:
            _, length, name, genome, kind, component, reference, _ = fragments[frag]
            if not (0 <= left < right <= int(length) and strand in (-1, 1)):
                raise ValueError(f"Invalid coordinates or strand in region {key}")
            if (kind, component, reference) == ("chromosome", "NUC", "1"):
                sides[int(genome)] = Interval(
                    "chr" + name, left, right, "+" if strand == 1 else "-"
                )
        if len(sides) != 2:
            continue

        blocks.append((sides[HUMAN], key, sides[source["mouseGenomeDbId"]]))

    order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    blocks.sort(key=lambda b: (order.index(b[0].chrom), b[0].start, b[1]))

    # BEDPE keeps both intervals ascending. Compara supplies no block score.
    body = "".join(
        f"{h.chrom}\t{h.start}\t{h.end}\t{m.chrom}\t{m.start}\t{m.end}\t"
        f"{key}\t.\t{h.strand}\t{m.strand}\n"
        for h, key, m in blocks
    )
    return body.encode("ascii")


def main() -> None:
    for source in RECORD["sources"]:
        folder = fetch(source)
        check_analysis(folder, source)
        data = extract(folder, source)
        name = RECORD["outputs"][source["mouse"]]["path"]
        expected = RECORD["distribution"]["artifacts"][name]
        if (
            len(data) != expected["fileSizeBytes"]
            or hashlib.sha256(data).hexdigest() != expected["sha256"]
        ):
            raise ValueError(f"Output differs from the accepted extract for {name}")

        path = ROOT / name
        path.parent.mkdir(exist_ok=True)
        temporary = path.with_suffix(".part")
        temporary.write_bytes(data)
        temporary.replace(path)
        print(f"{path.name}: {len(data.splitlines())} verified regions")


if __name__ == "__main__":
    main()
