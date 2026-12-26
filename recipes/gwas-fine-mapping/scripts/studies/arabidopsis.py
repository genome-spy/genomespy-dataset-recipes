"""Match field measurements to the imputed 1001 Genomes calls and IBS matrix."""

import csv
import gzip
import shutil
import tarfile
from contextlib import closing
from pathlib import Path

import h5py  # type: ignore[import-not-found]
import numpy as np  # type: ignore[import-not-found]
from openpyxl import load_workbook  # type: ignore[import-untyped]

from .files import DATA, META, encode
from .genes import TAIR10, annotations
from .regression import regress, write_scan

TRAITS = {
    261: ("FT10", "days"),
    262: ("FT16", "days"),
    704: ("RL", "leaves"),
    705: ("CL", "leaves"),
    706: ("RBN", "branches"),
    707: ("Diameter", "AraPheno 707 units"),
    700: ("Length", "AraPheno 700 units"),
    518: ("rFitness mhi", "relative fitness"),
    520: ("rFitness mli", "relative fitness"),
    522: ("rFitness thi", "relative fitness"),
    524: ("rFitness tli", "relative fitness"),
}


def arapheno(key: int, name: str) -> dict[str, float]:
    observations: dict[str, list[float]] = {}
    with (DATA / f"{key}.csv").open(encoding="utf-8") as source:
        for record in csv.DictReader(source):
            if record["phenotype_name"] != name:
                raise ValueError(f"Unexpected AraPheno trait {key}")
            observations.setdefault(record["accession_id"], []).append(
                float(record["phenotype_value"])
            )
    return {k: float(np.mean(v)) for k, v in observations.items()}


def rainfall() -> dict[str, dict[str, float]]:
    """Use only the original field study and its accession quality filter."""
    with closing(
        load_workbook(DATA / "S_DATASETS.xlsx", read_only=True, data_only=True)
    ) as book:
        eligible = {
            int(row[0])
            for row in book["D1_quality_1001G"].values
            if len(row) == 14 and row[-1] == 1
        }
        rows = book["D4_datsummary"].iter_rows(min_row=4, values_only=True)
        header = next(rows)
        if header[:4] != ("id", "site", "water", "indpop") or header[-1] != "Fitness":
            raise ValueError("Check rainfall measurement columns")
        traits: dict[str, dict[str, float]] = {
            k: {} for k in ("mhi", "mli", "thi", "tli")
        }
        for row in rows:
            if not row or row[0] not in eligible or row[3] != "i":
                continue
            accession = str(int(row[0]))
            values = traits[row[1][0] + row[2] + "i"]
            if accession in values or not np.isfinite(row[-1]) or row[-1] < 0:
                raise ValueError("Check rainfall fitness by accession")
            values[accession] = float(row[-1])
    return traits


def cohort(
    observations: dict[str, float], ids: list[str], ibs: np.ndarray
) -> tuple[list[int], np.ndarray, np.ndarray]:
    ix = [i for i, k in enumerate(ids) if k in observations]
    y = np.array([observations[ids[i]] for i in ix])
    # Relatedness is centered within the measured accessions of each trait.
    kinship = ibs[np.ix_(ix, ix)]
    kinship -= kinship.mean(axis=0)
    kinship -= kinship.mean(axis=1, keepdims=True)
    return ix, y, np.linalg.eigh(kinship)[1][:, -5:].T


def prepare(study: str, out: Path) -> None:
    field = study == "arabidopsis-rainfall"
    expected = META["validation"][study]
    sizes, genes = annotations(study)
    if sizes != TAIR10 or len(genes) != expected["genes"]:
        raise ValueError("Unexpected TAIR10 chromosome or gene count")
    (out / "genes.json.bgz").write_bytes(gzip.compress(encode(genes), mtime=0))
    files = ["imputed_snps_binary.hdf5", "kinship_ibs_mac5.hdf5"]
    with tarfile.open(DATA / "1001_SNP_MATRIX.tar.gz") as archive:
        for name in files:
            stream = archive.extractfile("1001_SNP_MATRIX/" + name)
            if stream is None:
                raise ValueError(f"Missing {name}")
            with stream, (out.parent / name).open("wb") as target:
                shutil.copyfileobj(stream, target)
    with (
        h5py.File(out.parent / files[0]) as panel,
        h5py.File(out.parent / files[1]) as related,
        (out / "positions.bin").open("wb") as positions,
        gzip.GzipFile(out / "calls.bgz", "wb", compresslevel=2, mtime=0) as calls,
    ):
        ids = panel["accessions"].asstr()[:].tolist()
        if (
            ids != related["accessions"].asstr()[:].tolist()
            or len(set(ids)) != 1135
            or len(ids) != 1135
        ):
            raise ValueError("Inconsistent 1001 Genomes sample order")
        ibs = related["kinship"][:]
        if field:
            measurements = rainfall()
            scans = {k: (k, "relative fitness") for k in measurements}
            cohorts = [cohort(v, ids, ibs) for v in measurements.values()]
            selected = cohorts[0][0]
            if len(selected) != expected["samples"] or any(
                ix != selected for ix, _, _ in cohorts
            ):
                raise ValueError("Expected 507 matched accessions in each treatment")
            # Pack only the matched calls and use the same order in every scan.
            ids = [ids[i] for i in selected]
            cohorts = [
                (list(range(len(ids))), y / y.mean(), axes) for _, y, axes in cohorts
            ]
        else:
            scans = {str(k): v for k, v in TRAITS.items()}
            cohorts = [
                cohort(arapheno(k, trait), ids, ibs) for k, (trait, _) in TRAITS.items()
            ]
        sample_sets = {tuple(ix) for ix, _, _ in cohorts}
        snps = panel["snps"]
        bp = panel["positions"]
        if snps.attrs["data_format"] != "binary" or list(bp.attrs["chrs"]) != [
            c.encode() for c in sizes
        ]:
            raise ValueError("Unexpected call encoding or chromosome order")
        blocks: list[list[np.ndarray]] = [[] for _ in cohorts]
        base = 0
        for (lo, hi), size in zip(bp.attrs["chr_regions"], sizes.values(), strict=True):
            pos = bp[lo:hi].astype("i8")
            if pos[0] < 1 or pos[-1] > size or np.any(np.diff(pos) <= 0):
                raise ValueError("Unsorted or out of bounds SNPs")
            for start in range(lo, hi, 16384):
                block = snps[start : min(hi, start + 16384)]
                if block.min() < 0 or block.max() > 1:
                    raise ValueError("Expected complete binary calls")
                if field:
                    block = block[:, selected]
                keep = np.ones(len(block), bool)
                for sample_indices in sample_sets:
                    af = block[:, sample_indices].mean(axis=1)
                    keep &= (af >= 0.05) & (af <= 0.95)
                if not keep.any():
                    continue
                x = block[keep]
                index = np.flatnonzero(keep) + start - lo
                (pos[index] + base - 1).astype("<u4").tofile(positions)
                calls.write(np.packbits(x, axis=1, bitorder="little").tobytes())
                for (ix, y, axes), parts in zip(cohorts, blocks, strict=True):
                    parts.append(regress(x[:, ix], y, axes))
            base += size
            print("TAIR10 through", base, flush=True)
    traits = []
    for (key, (trait_name, units)), (ix, y, axes), parts in zip(
        scans.items(), cohorts, blocks, strict=True
    ):
        stats = np.concatenate(parts, axis=1)
        if stats.shape[1] != expected["markers"]:
            raise ValueError("Unexpected marker count")
        scan = write_scan(out, key, stats, y, units)
        traits.append(dict(name=trait_name, samples=ix, axes=axes.tolist(), **scan))
    contigs = [dict(name="chr" + c, size=s) for c, s in sizes.items()]
    (out / "study.json").write_bytes(
        encode(dict(contigs=contigs, stride=(len(ids) + 7) // 8, traits=traits))
    )
