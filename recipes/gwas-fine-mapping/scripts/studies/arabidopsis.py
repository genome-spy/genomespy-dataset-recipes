"""Match AraPheno accessions to the imputed 1001 Genomes calls and IBS matrix."""

import csv
import gzip
import shutil
import tarfile
from pathlib import Path

import h5py  # type: ignore[import-not-found]
import numpy as np  # type: ignore[import-not-found]

from .files import DATA, encode
from .genes import annotations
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


def cohort(
    key: int, name: str, ids: list[str], ibs: np.ndarray
) -> tuple[list[int], np.ndarray, np.ndarray]:
    observations: dict[str, list[float]] = {}
    with (DATA / f"{key}.csv").open(encoding="utf-8") as source:
        for record in csv.DictReader(source):
            if record["phenotype_name"] != name:
                raise ValueError(f"Unexpected AraPheno trait {key}")
            observations.setdefault(record["accession_id"], []).append(
                float(record["phenotype_value"])
            )
    ix = [i for i, k in enumerate(ids) if k in observations]
    y = np.array([np.mean(observations[ids[i]]) for i in ix])
    # Relatedness is centered within the measured accessions of each trait.
    kinship = ibs[np.ix_(ix, ix)]
    kinship -= kinship.mean(axis=0)
    kinship -= kinship.mean(axis=1, keepdims=True)
    return ix, y, np.linalg.eigh(kinship)[1][:, -5:].T


def prepare(out: Path) -> None:
    sizes, genes = annotations("arabidopsis")
    if list(sizes.values()) != [30427671, 19698289, 23459830, 18585056, 26975502]:
        raise ValueError("Expected five nuclear TAIR10 chromosomes")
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
        cohorts = [cohort(k, name, ids, ibs) for k, (name, _) in TRAITS.items()]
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
                keep = np.ones(len(block), bool)
                for ix, _, _ in cohorts:
                    af = block[:, ix].mean(axis=1)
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
    for (key, (name, units)), (ix, y, axes), parts in zip(
        TRAITS.items(), cohorts, blocks, strict=True
    ):
        stats = np.concatenate(parts, axis=1)
        if stats.shape[1] != 1667097:
            raise ValueError("Unexpected marker count")
        scan = write_scan(out, str(key), stats, y, units)
        traits.append(dict(name=name, samples=ix, axes=axes.tolist(), **scan))
    contigs = [dict(name="chr" + c, size=s) for c, s in sizes.items()]
    (out / "study.json").write_bytes(
        encode(dict(contigs=contigs, stride=(len(ids) + 7) // 8, traits=traits))
    )
