"""Read the HDRA rice and DGRP fly panels with shared PLINK genotype filters."""

import csv
import gzip
from collections import Counter
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
import rdata  # type: ignore[import-not-found]

from .files import DATA, META, encode
from .genes import annotations
from .regression import pack, regress, write_scan

Traits = dict[str, dict[str, float]]
RICE = "HDRA-G6-4-RDP1-RDP2-NIAS-sativa-only"
FLY = "dgrp2.biallelic.common"


def rice_traits() -> Traits:
    with gzip.open(
        DATA / "phenoAvLen_G6_4_RDP12_ALL.txt.gz", "rt", encoding="utf-8"
    ) as stream:
        next(stream)
        lengths = {iid: float(y) for _, iid, y in (s.split() for s in stream)}
    with (DATA / f"{RICE}.sample_map.rev1.tsv").open(encoding="utf-8") as stream:
        match = {
            r[0]: r[2].removeprefix("IRGC")
            for r in csv.reader(stream, delimiter="\t")
            if r[4] in ("RDP1", "RDP2")
        }
    counts = Counter(match.values())
    traits = {
        "grain": {
            k: lengths[v] for k, v in match.items() if counts[v] == 1 and v in lengths
        }
    }

    # RDP1 identifiers are NSFTV numbers, not row numbers or variety names.
    columns = {
        "amylose": "Amylose content",
        "protein": "Protein content",
        "width": "Seed width",
        "height": "Plant height",
        "leaf": "Flag leaf length",
        "panicle": "Panicle length",
        "fertility": "Panicle fertility",
        "arkansas": "Flowering time at Arkansas",
        "faridpur": "Flowering time at Faridpur",
        "aberdeen": "Flowering time at Aberdeen",
    }
    with (DATA / "RiceDiversity_44K_Phenotypes_34traits_PLINK.txt").open(
        encoding="utf-8"
    ) as stream:
        records = list(csv.DictReader(stream, delimiter="\t"))
    rows = {"NSFTV" + r["NSFTVID"]: r for r in records}
    if len(rows) != len(records):
        raise ValueError("Duplicate NSFTV phenotype ID")
    for name, column in columns.items():
        traits[name] = {
            k: float(rows[v][column])
            for k, v in match.items()
            if counts[v] == 1 and v in rows and rows[v][column] != "NA"
        }
    return traits


def fly_traits() -> Traits:
    traits = {}
    for test in ("starvation", "chillcoma", "startle"):
        for sex in ("female", "male"):
            name = f"{test}.{sex}"
            with (DATA / f"{name}.csv").open(encoding="utf-8") as stream:
                traits[name] = {
                    line: float(value) for line, value in csv.reader(stream)
                }
    return traits


def genotypes(panel: str, traits: Traits, sizes: dict[str, int]) -> tuple:
    prefix = RICE if panel == "rice" else FLY
    ids = [
        row.split()[1]
        for row in (DATA / f"{prefix}.fam").read_text(encoding="utf-8").splitlines()
    ]
    packed = (DATA / f"{prefix}.bed").read_bytes()
    if packed[:3] != b"\x6c\x1b\x01" or len(set(ids)) != len(ids):
        raise ValueError("Expected SNP-major PLINK BED with unique sample IDs")
    stride = (len(ids) + 3) // 4
    bed = np.frombuffer(packed, "u1", offset=3).reshape(-1, stride)
    # PLINK codes 00, 01, 10, 11 are A1/A1, missing, A1/A2, A2/A2.
    codes = ((bed[:, :, None] >> np.arange(0, 8, 2, dtype="u1")) & 3).reshape(
        len(bed), -1
    )
    limit = 0.07 if panel == "rice" else 0.1
    selected = [i for i, k in enumerate(ids) if any(k in t for t in traits.values())]
    missing = (codes[:, selected] == 1).mean(axis=0)
    selected = [i for i, m in zip(selected, missing, strict=True) if m <= limit]
    samples = [ids[i] for i in selected]
    x = codes[:, selected]
    keep = ~(x == 1).any(axis=1)
    starts = dict(zip(sizes, np.cumsum([0, *sizes.values()])[:-1], strict=True))
    positions = []
    with (DATA / f"{prefix}.bim").open(encoding="utf-8") as stream:
        for i, row in enumerate(stream):
            chrom, _, _, bp, a, b = row.split()
            if chrom == "23" and panel == "fly":
                chrom = "X"
            if not 1 <= int(bp) <= sizes[chrom]:
                raise ValueError(row)
            positions.append(starts[chrom] + int(bp) - 1)
            if panel == "fly" and (
                a not in {"A", "C", "G", "T"} or b not in {"A", "C", "G", "T"}
            ):
                keep[i] = False
    if len(positions) != len(bed):
        raise ValueError("Mismatched BED and BIM")
    pos, idx, n = np.unique(positions, return_index=True, return_counts=True)
    unique = (n == 1) & keep[idx]
    pos = pos[unique]
    calls = np.array([2, 255, 1, 0], dtype="u1")[x[idx[unique]]]
    # All traits share one marker axis, including the complete-call filter.
    common = np.ones(len(pos), dtype=bool)
    for trait in traits.values():
        freq = (
            calls[:, [i for i, k in enumerate(samples) if k in trait]].mean(axis=1) / 2
        )
        common &= (freq >= 0.05) & (freq <= 0.95)
    return samples, pos[common].astype("<u4"), calls[common]


def covariates(panel: str, samples: list[str], calls: Any) -> Any:
    if panel == "fly":
        data = rdata.read_rda(DATA / "dgrp2.r6.adjustData.RData")
        inv = ["In_2L_t", "In_2R_NS", "In_3R_P", "In_3R_K", "In_3R_Mo"]
        return np.column_stack(
            [
                data["pcs"].loc[samples].iloc[:, :5],
                data["inv"].loc[samples, inv],
                data["wolba"].loc[samples] == "y",
            ]
        ).astype(float)
    # One marker per ten in genomic order for the relatedness matrix.
    x = calls[::10].astype(float)
    x -= x.mean(axis=1, keepdims=True)
    x /= x.std(axis=1, keepdims=True)
    return np.linalg.eigh(x.T @ x)[1][:, -5:]


UNITS = {
    "grain": "mm",
    "protein": "%",
    "amylose": "%",
    "width": "mm",
    "leaf": "cm",
    "panicle": "cm",
    "height": "cm",
    "fertility": "fraction",
    "arkansas": "days",
    "aberdeen": "days",
    "faridpur": "days",
    "starvation": "hours",
    "chillcoma": "minutes",
    "startle": "seconds",
}


def prepare(panel: str, out: Path) -> None:
    sizes, genes = annotations(panel)
    traits = rice_traits() if panel == "rice" else fly_traits()
    ids, pos, calls = genotypes(panel, traits, sizes)
    cov = covariates(panel, ids, calls)
    (out / "genes.json.bgz").write_bytes(gzip.compress(encode(genes), mtime=0))
    pos.tofile(out / "positions.bin")

    (out / "calls.bgz").write_bytes(gzip.compress(pack(calls), mtime=0))
    contigs = [dict(name="chr" + k, size=v) for k, v in sizes.items()]
    counts = np.histogram(pos, bins=np.cumsum([0, *sizes.values()]))[0]
    if min(counts) < 2 or np.any(pos[1:] <= pos[:-1]):
        raise ValueError("Invalid chromosome coverage")
    print(panel, len(genes), len(ids), len(pos), counts, flush=True)

    scans = []
    for name, trait in traits.items():
        ix = [i for i, k in enumerate(ids) if k in trait]
        y = np.array([trait[ids[i]] for i in ix])
        a = cov[ix]
        q, r = np.linalg.qr(a - a.mean(axis=0))
        if np.min(np.abs(r.diagonal())) < 1e-8:
            raise ValueError("Dependent covariates")
        q *= np.sign(r.diagonal())
        stats = np.concatenate(
            [
                regress(calls[j : j + 4096, ix], y, q.T)
                for j in range(0, len(pos), 4096)
            ],
            axis=1,
        )
        scan = write_scan(out, name, stats, y, UNITS[name.split(".")[0]])
        scans.append(dict(name=name, samples=ix, axes=q.T.tolist(), bits=2, **scan))
    manifest = dict(
        contigs=contigs, stride=(len(ids) + 3) // 4, traits=scans, coding="BIM A1"
    )
    (out / "study.json").write_bytes(encode(manifest))
    checks = META["validation"][panel]
    if (len(ids), len(pos), len(genes)) != (
        checks["samples"],
        checks["markers"],
        checks["genes"],
    ):
        raise ValueError(f"Unexpected panel dimensions for {panel}")
    if {s["name"]: len(s["samples"]) for s in scans} != checks["traitSamples"]:
        raise ValueError("Check trait sample matching")
