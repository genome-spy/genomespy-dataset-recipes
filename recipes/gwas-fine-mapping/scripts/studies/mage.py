"""Join MAGE v1 expression and eQTL covariates to autosomal Omni chip genotypes."""

import gzip
import io
import re
import struct
import zlib
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]

from .files import DATA, encode
from .human import check_phase3
from .regression import pack, regress, write_scan

TRAITS = {
    "ENSG00000164308": "ERAP2",
    "ENSG00000134184": "GSTM1",
    "ENSG00000179344": "HLA-DQB1",
    "ENSG00000128604": "IRF5",
    "ENSG00000136573": "BLK",
    "ENSG00000089127": "OAS1",
    "ENSG00000172057": "ORMDL3",
}


def member(offset: int, name: str) -> gzip.GzipFile:
    """Verify local ZIP headers and CRCs in the two-member byte range."""
    with (DATA / "expression.range").open("rb") as source:
        source.seek(offset)
        header = source.read(30)
        crc, size, _, width, extra = struct.unpack_from("<IIIHH", header, 14)
        if header[:4] != b"PK\x03\x04" or not source.read(width).decode().endswith(
            "/" + name
        ):
            raise ValueError(f"Missing MAGE member {name}")
        source.seek(extra, 1)
        contents = zlib.decompress(source.read(size), -15)
        if zlib.crc32(contents) != crc:
            raise ValueError(f"Corrupt MAGE member {name}")
        return gzip.GzipFile(fileobj=io.BytesIO(contents))


def phenotypes(ids: list[str]) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    with member(0, "inverse_normal_TMM.filtered.TSS.MAGE.v1.0.bed.gz") as source:
        donors = next(source).decode().split()[4:]
        index = {k: i for i, k in enumerate(ids)}
        if len(set(donors)) != 731 or len(donors) != 731 or len(index) != len(ids):
            raise ValueError("Check MAGE and Omni sample IDs")
        # Zero-based donor columns implicated in the v1 sample swap notice.
        ix = [i for i, k in enumerate(donors) if k in index and i not in (27, 479)]
        if len(ix) != 494:
            raise ValueError("Expected 494 matched donors")
        traits = {}
        for line in source:
            gene, values = line.split(b"\t", 4)[3:]
            key = gene.decode().split(".")[0]
            if key in TRAITS:
                traits[TRAITS[key]] = np.fromstring(values, sep="\t")[ix]
    with member(5625693475 - 5577063925, "eQTL_covariates.tab.gz") as source:
        if next(source).decode().split()[1:] != donors:
            raise ValueError("Covariates and outcomes disagree on donor order")
        cov = []
        for line in source:
            covariate, *fields = line.split()
            if covariate == b"sex":
                if set(fields) != {b"XX", b"XY"}:
                    raise ValueError("Invalid sex coding")
                cov.append([float(fields[i] == b"XY") for i in ix])
            else:
                cov.append([float(fields[i]) for i in ix])
    a = np.array(cov).T
    a -= a.mean(axis=0)
    if a.shape[1] != 66 or np.linalg.matrix_rank(a) != 66:
        raise ValueError("Expected 66 independent adjustment columns")
    return np.array([index[donors[i]] for i in ix]), np.linalg.qr(a)[0].T, traits


def prepare(out: Path, genes: list[dict[str, Any]]) -> None:
    offsets: dict[bytes, int] = {}
    contigs: list[dict[str, Any]] = []
    total = 0
    positions: list[int] = []
    alleles = []
    with gzip.open(DATA / "omni.vcf.gz", "rb") as vcf:
        for line in vcf:
            match = re.match(rb"##contig=<ID=(\d+),length=(\d+),assembly=b37>", line)
            if match and 1 <= int(match[1]) <= 22:
                if int(match[1]) != len(contigs) + 1:
                    raise ValueError("Invalid autosome order")
                offsets[match[1]] = total
                contigs.append(dict(name="chr" + match[1].decode(), size=int(match[2])))
                total += int(match[2])
            if line.startswith(b"#CHROM"):
                break
        ids = line.decode().split()[9:]
        take, axes, traits = phenotypes(ids)
        check_phase3([ids[i] for i in take])
        n = len(take)
        calls = np.empty((613015, n), dtype="u1")
        for line in vcf:
            chrom, pos, _, ref, alt, _, flag, _, fmt, genotypes = line.split(b"\t", 9)
            if (
                chrom not in offsets
                or flag != b"PASS"
                or ref not in (b"A", b"C", b"G", b"T")
                or alt not in (b"A", b"C", b"G", b"T")
            ):
                continue
            start = offsets[chrom] + int(pos) - 1
            if positions and start == positions[-1]:
                continue
            # This pinned VCF contains GT alone. Count the two allele digits.
            if fmt != b"GT" or len(genotypes) != 4 * len(ids):
                raise ValueError("Unexpected Omni genotype layout")
            pairs = np.frombuffer(genotypes, "u1").reshape(-1, 4)[take, ::2]
            if pairs.min() < 48 or pairs.max() > 49:
                continue
            dosage = pairs.sum(axis=1) - 96
            if 0.1 * n <= dosage.sum() <= 1.9 * n:
                calls[len(positions)] = dosage
                positions.append(start)
                alleles.append(f"{ref.decode()} > {alt.decode()}")
    if (
        len(contigs) != 22
        or len(positions) != len(calls)
        or np.any(np.diff(positions) <= 0)
    ):
        raise ValueError("Check Omni autosome coverage")
    np.array(positions, dtype="<u4").tofile(out / "positions.bin")
    with gzip.GzipFile(out / "calls.bgz", "wb", compresslevel=2, mtime=0) as stream:
        for j in range(0, len(calls), 8192):
            stream.write(pack(calls[j : j + 8192]))
    scans = []
    for name in TRAITS.values():
        y = traits[name]
        stats = np.concatenate(
            [regress(calls[j : j + 8192], y, axes) for j in range(0, len(calls), 8192)],
            axis=1,
        )
        scans.append(
            dict(name=name, **write_scan(out, name, stats, y, "inverse-normal TMM"))
        )
    cohort = dict(bits=2, samples=list(range(n)), axes=axes.tolist())
    study = dict(
        contigs=contigs,
        stride=(n + 3) // 4,
        alleles=alleles,
        cohort=cohort,
        traits=scans,
        overviewBin=16384,
    )
    (out / "study.json").write_bytes(encode(study))
    records = [dict(g, locus=g["symbol"], description="RefSeq · GRCh37") for g in genes]
    (out / "genes.json.bgz").write_bytes(gzip.compress(encode(records), mtime=0))
