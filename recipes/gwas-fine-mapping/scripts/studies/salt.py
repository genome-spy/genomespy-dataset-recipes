"""Join Campbell et al. biomass means to the HDRA assay by NSFTV number."""

import gzip
import tarfile
from collections import Counter
from contextlib import closing
from zipfile import ZipFile

import numpy as np  # type: ignore[import-not-found]
from openpyxl import load_workbook  # type: ignore[import-untyped]

from .files import DATA


def rice_salt() -> tuple:
    traits = {
        "shoot": "dry biomass",
        "shootSalt": "dry biomass",
        "shootRatio": "ratio",
        "root": "dry biomass",
        "rootSalt": "dry biomass",
        "rootRatio": "ratio",
    }
    values = {}
    with closing(
        load_workbook(DATA / "pgen.1006823.s025.xlsx", read_only=True, data_only=True)
    ) as book:
        rows = book["Biomass"].values
        header = next(rows)
        columns = [
            header.index(f"{part} BM {condition}")
            for part in ("Shoot", "Root")
            for condition in ("Control LSMEAN", "Salt LSMEAN", "Ratio")
        ]
        for row in rows:
            if not row[0].startswith("NSFTV_"):
                continue
            name = row[0].replace("NSFTV_", "NSFTV")
            y = [row[i] for i in columns]
            if "NA" in y:
                continue
            if name in values or not np.isfinite(y).all():
                raise ValueError("Check biomass by accession")
            values[name] = y

    # Read only the map from the authors' supplementary software archive.
    with (
        ZipFile(DATA / "ncomms10532-s7.zip") as bundle,
        bundle.open("59327_2_data_set_1501144_ny2y55.gz") as source,
        tarfile.open(fileobj=source, mode="r:gz") as archive,
    ):
        table = archive.extractfile("PACK/HDRA-G6-4-snp-map.tsv")
        if not table:
            raise ValueError("Missing HDRA map")
        markers = [
            (r[0], (r[1].removeprefix(b"Chr").decode(), int(r[2])))
            for r in map(bytes.split, table)
        ]

    counts = Counter(site for _, site in markers)
    sites, calls = [], []
    coding = {b"AA": 0, b"AB": 1, b"BB": 2, b"NoCall": 3}
    with gzip.open(DATA / "GSE71553_Matrix.csv.gz", "rb") as matrix:
        # Each genotype is followed by signal intensity. RDP1 comes first.
        header = next(matrix).decode().strip().split(",")
        indices = [i for i in range(1, len(header), 2) if header[i] in values]
        samples = [header[i] for i in indices]
        if not samples or len(samples) != len(set(samples)):
            raise ValueError("Expected distinct HDRA matches")
        for (marker, site), line in zip(markers, matrix, strict=True):
            fields = line.split(b",", indices[-1] + 1)
            if fields[0] != marker:
                raise ValueError("GEO and HDRA marker order differs")
            if counts[site] != 1:
                continue
            row = bytes(coding[fields[i]] for i in indices)
            if 3 not in row:
                sites.append(site)
                calls.append(row)
    genotypes = np.frombuffer(b"".join(calls), dtype="u1").reshape(
        len(sites), len(samples)
    )
    return sites, None, genotypes, traits, samples, values
