"""Small genome-wide panels with the same samples for every trait."""

import gzip
import tarfile
from contextlib import closing
from pathlib import Path

import numpy as np  # type: ignore[import-not-found]
from openpyxl import load_workbook  # type: ignore[import-untyped]

from .files import DATA, META, encode
from .genes import annotations
from .regression import pack, regress, write_scan
from .salt import rice_salt


def rice() -> tuple:
    header, *rows = (DATA / "plantgrainPhenotypes.txt").read_text().splitlines()
    traits = dict(PH="cm", PL="cm", FLL="mm", FLW="mm", SL="mm", SW="mm", SR="ratio")
    if header.split()[1:] != list(traits):
        raise ValueError("Check rice trait order")
    values = {row[0]: list(map(float, row[1:])) for row in map(str.split, rows)}
    if len(values) != len(rows):
        raise ValueError("Duplicate rice accession")
    with tarfile.open(DATA / "GBSgenotypes.tar.gz") as archive:
        genetic_map = archive.extractfile("GBSnew.map")
        pedigree = archive.extractfile("GBSnew.ped")
        if not genetic_map or not pedigree:
            raise ValueError("Missing PED or MAP")
        markers = [(r[0].decode(), int(r[3])) for r in map(bytes.split, genetic_map)]
        samples, calls = [], []
        for line in pedigree:
            fields = line.split(None, 6)
            name = fields[1].decode()
            if name in values:
                samples.append(name)
                # The PED stores single bases separated by one space.
                bases = np.frombuffer(fields[6].strip(), dtype=np.uint8)[::2]
                calls.append(bases.reshape(len(markers), 2))
    x = np.asarray(calls).transpose(1, 0, 2)
    keep = (x != ord("0")).all(axis=(1, 2))
    x = x[keep]
    first = x.min(axis=(1, 2))
    other = x.max(axis=(1, 2))
    if not ((x == first[:, None, None]) | (x == other[:, None, None])).all():
        raise ValueError("Expected biallelic rice calls")
    counts = (x == first[:, None, None]).sum(axis=2, dtype=np.uint8)
    sites = [m for m, k in zip(markers, keep, strict=True) if k]
    return sites, first.view("S1"), counts, traits, samples, values


def wheat() -> tuple:
    traits = dict(DH="days", GFD="days", GNPS="grains", GWPS="g", PH="cm", GY="g")
    with closing(
        load_workbook(DATA / "Phenotypic_Data.xlsx", read_only=True, data_only=True)
    ) as book:
        rows = book.active.values
        header = next(rows)
        columns = [header.index(key + "_Pooled") for key in traits]
        values = {r[0]: [r[j] for j in columns] for r in rows}
        if len(values) != book.active.max_row - 1:
            raise ValueError("Check wheat phenotype IDs")
    sites, alleles, calls = [], [], []
    with closing(
        load_workbook(DATA / "Genotypic_Data.xlsx", read_only=True, data_only=True)
    ) as book:
        rows = book.active.values
        samples = next(rows)[11:]
        for row in rows:
            a, b = row[1].split("/")
            allowed = {a + a, a + b, b + a, b + b, "NA"}
            if not allowed.issuperset(row[11:]):
                raise ValueError(f"Check genotypes for {row[0]}")
            sites.append((row[2], int(row[3])))
            alleles.append(a)
            calls.append([3 if gt == "NA" else gt.count(a) for gt in row[11:]])
    return (
        sites,
        np.asarray(alleles, dtype="S1"),
        np.asarray(calls, dtype=np.uint8),
        traits,
        samples,
        values,
    )


def prepare(panel: str, out: Path) -> None:
    read = {"temperate-rice": rice, "wheat": wheat, "rice-salt": rice_salt}[panel]
    sites, bases, calls, traits, samples, values = read()
    n = len(samples)
    if len(set(samples)) != n or not set(samples).issubset(values):
        raise ValueError("Expected distinct matched sample IDs")
    if bases is not None and not np.isin(bases, [b"A", b"C", b"G", b"T"]).all():
        raise ValueError("Invalid counted allele")
    sizes, genes = annotations("temperate-rice" if panel == "rice-salt" else panel)
    offsets = dict(zip(sizes, np.cumsum([0, *sizes.values()])[:-1], strict=True))
    if any(not 1 <= bp <= sizes[c] for c, bp in sites):
        raise ValueError("Marker outside assembly")
    positions = np.array([offsets[c] + bp - 1 for c, bp in sites])
    observed = calls != 3
    dosage = np.mean(calls, axis=1, where=observed)
    keep = (observed.mean(axis=1) >= 0.9) & (dosage >= 0.1) & (dosage <= 1.9)
    indices = np.flatnonzero(keep)
    order = indices[np.argsort(positions[indices])]
    pos = positions[order]
    counts = np.histogram(pos, bins=np.cumsum([0, *sizes.values()]))[0]
    if min(counts) < 2 or np.any(np.diff(pos) <= 0):
        raise ValueError("Check distinct marker positions and chromosome coverage")
    checks = META["validation"][panel]
    if (n, len(pos), len(genes)) != (
        checks["samples"],
        checks["markers"],
        checks["genes"],
    ):
        raise ValueError(f"Unexpected panel dimensions for {panel}")
    print(panel, len(genes), n, len(pos), counts, flush=True)
    (out / "genes.json.bgz").write_bytes(gzip.compress(encode(genes), mtime=0))
    pos.astype("<f8" if sum(sizes.values()) > 2**32 else "<u4").tofile(
        out / "positions.bin"
    )
    (out / "calls.bgz").write_bytes(gzip.compress(pack(calls[order]), mtime=0))

    # Impute after matching, before both PCA and regression. The viewer
    # reconstructs the same means from the selected calls for signed LD.
    x = np.where(observed[order], calls[order], dosage[order, None])
    z = (x - x.mean(axis=1, keepdims=True)) / x.std(axis=1, keepdims=True)
    axes = np.linalg.eigh(z.T @ z)[1][:, -5:].T
    cohort = dict(samples=list(range(n)), axes=axes.tolist(), bits=2)
    if not observed[order].all():
        cohort["missing"] = "mean"
    phenotypes = np.array([values[k] for k in samples], dtype=float)
    scans = []
    for (name, unit), y in zip(traits.items(), phenotypes.T, strict=True):
        stats = regress(x, y, axes)
        scans.append(dict(name=name, **write_scan(out, name, stats, y, unit)))
    manifest = dict(
        contigs=[dict(name="chr" + k, size=v) for k, v in sizes.items()],
        stride=(n + 3) // 4,
        cohort=cohort,
        traits=scans,
    )
    if bases is not None:
        manifest["countedAlleles"] = bases[order].tobytes().decode()
    manifest["overviewBin"] = 1
    (out / "study.json").write_bytes(encode(manifest))
