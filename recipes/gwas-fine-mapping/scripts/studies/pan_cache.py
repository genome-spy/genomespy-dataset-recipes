"""Decode the pinned Pan-UKB EUR Hail parts into signed lower-triangular Zarr v3."""

import gzip
import json
import math
import struct
from collections.abc import Iterator
from io import BytesIO
from pathlib import Path
from typing import Any

import lz4.block  # type: ignore[import-not-found]
import numpy as np  # type: ignore[import-not-found]
import zarr  # type: ignore[import-not-found]

from .files import DATA, META, encode

CHUNK = 256


def unpack(name: str, part: str) -> bytes:
    source = next(s for s in META["sources"] if s.get("file") == name)
    if not source["url"].endswith("/parts/" + part):
        raise ValueError(f"Unexpected Hail partition {name}")
    with (DATA / name).open("rb") as f:
        return b"".join(
            lz4.block.decompress(f.read(int.from_bytes(size, "little")))
            for size in iter(lambda: f.read(4), b"")
        )


def variants(data: bytes) -> Iterator[tuple[str, int, str, str, str, float, int]]:
    """Read the release's LEB128 lengths and optional rsID field."""
    stream = BytesIO(data)

    def number() -> int:
        n = 0
        for shift in range(0, 70, 7):
            digit = stream.read(1)[0]
            n |= (digit & 127) << shift
            if digit < 128:
                return n
        raise ValueError("Invalid Hail integer")

    def string() -> str:
        return stream.read(number()).decode()

    while (flag := stream.read(1)) == b"\x01":
        mask = stream.read(1)[0]
        chrom, pos = string(), number()
        if mask not in (0, 4) or number() != 2 or stream.read(1) != b"\x00":
            raise ValueError("Unexpected Hail schema")
        ref, alt = string(), string()
        rs = "" if mask else string()
        af = struct.unpack("<d", stream.read(8))[0]
        yield chrom, pos - 1, ref, alt, rs, af, number()
    if flag != b"\x00" or stream.read():
        raise ValueError("Invalid Hail partition terminator")


def match(
    region: tuple[int, int, int],
    snps: list[dict[str, Any]],
    rows: dict,
    offsets: np.ndarray,
) -> tuple[np.ndarray, list[dict]]:
    k, start, end = region
    lookup = {(s["start"], s["ref"], s["alt"]): s for s in snps}
    if len(lookup) != len(snps):
        raise ValueError("Duplicate LDL association")
    markers = []
    indices = []
    for i, bounds in enumerate(rows["_jRangeBounds"]):
        a, b = [bounds[key]["locus"] for key in ("start", "end")]
        if a["contig"] != str(k) or a["position"] > end or b["position"] <= start:
            continue
        data = unpack(f"row{i}", rows["_partFiles"][i])
        for expected, row in zip(
            range(offsets[i], offsets[i + 1]), variants(data), strict=True
        ):
            chrom, x, ref, alt, rs, af, index = row
            if index != expected or chrom != str(k):
                raise ValueError("Inconsistent LD index")
            s = lookup.pop((x, ref, alt), None)
            if s is None:
                continue
            if not abs(s["af"] - af) < 0.001:
                raise ValueError("EUR ALT frequency mismatch")
            markers.append(
                dict(
                    chrom=f"chr{k}",
                    start=x,
                    odd=k % 2,
                    genes=s["genes"],
                    change=f"{ref} > {alt}",
                    allele=alt,
                    score=s["score"],
                    marker=rs or f"{k}:{x + 1}:{ref}:{alt}",
                    af=s["af"],
                    z=s["beta"] / s["se"],
                    beta=s["beta"],
                    se=s["se"],
                )
            )
            indices.append(index)
    if lookup or not indices or np.any(np.diff(indices) <= 0):
        raise ValueError("Missing or unordered markers in EUR LD")
    return np.array(indices), markers


def correlations(matrix: dict, idx: np.ndarray) -> np.ndarray:
    """Transpose upper Hail blocks and restore unit variance."""
    size = matrix["blockSize"]
    stride = math.ceil(matrix["nRows"] / size)
    groups = {i: np.flatnonzero(idx // size == i) for i in np.unique(idx // size)}
    n = len(idx)
    result = np.full((n, n), np.nan)
    for i, left in groups.items():
        for j, right in groups.items():
            if j < i:
                continue
            part = matrix["maybeFiltered"].index(int(j * stride + i))
            raw = unpack(f"block{i}-{j}", matrix["partFiles"][part])
            if struct.unpack_from("<ii?", raw) != (size, size, True):
                raise ValueError("Unexpected Hail matrix block layout")
            block = np.frombuffer(raw, "<f8", offset=9).reshape(size, size)
            result[np.ix_(right, left)] = block[
                np.ix_(idx[left] % size, idx[right] % size)
            ].T
            del block, raw
    diag = result.diagonal().copy()
    if not np.all((diag > 0.9) & (diag <= 1.00001)):
        raise ValueError("Unexpected LD diagonal")
    for i, row in enumerate(result):
        row[i + 1 :] = np.nan
        r = row[: i + 1]
        r /= np.sqrt(diag[i] * diag[: i + 1])
        if not np.all(np.abs(r) <= 1.000001):
            raise ValueError("Missing or invalid signed LD")
        np.clip(r, -1, 1, out=r)
        r[i] = 1
    return result.astype("<f4")


def prepare(
    out: Path,
    windows: dict[str, tuple[int, int, int]],
    regions: dict[str, list[dict[str, Any]]],
) -> None:
    with gzip.open(DATA / "rows.json.gz") as f:
        rows = json.load(f)
    with gzip.open(DATA / "table.json.gz") as f:
        offsets = np.cumsum(
            [0, *json.load(f)["components"]["partition_counts"]["counts"]]
        )
    matrix = json.loads((DATA / "matrix.json").read_bytes())
    if not offsets[-1] == matrix["nRows"] == matrix["nCols"]:
        raise ValueError("Hail variant and matrix dimensions differ")
    coverage = []
    for name, (chrom, start, end) in windows.items():
        idx, markers = match(windows[name], regions[name], rows, offsets)
        r = correlations(matrix, idx)
        folder = out / name
        folder.mkdir()
        (folder / "markers.json").write_bytes(encode(markers))
        for width in (0, 128, 512, 2048):
            best: dict[int, int] = {}
            for i, m in enumerate(markers):
                key = m["start"] // width if width else i
                if key not in best or m["score"] > markers[best[key]]["score"]:
                    best[key] = i
            ids = np.array(list(best.values()))
            selected = [markers[j] for j in ids]
            array = zarr.create_array(
                str(folder / f"{width}.zarr"),
                shape=(len(ids), len(ids)),
                dtype="<f4",
                chunks=(CHUNK, CHUNK),
                fill_value=np.nan,
                compressors=None,
                attributes={
                    "positions": [m["start"] for m in selected],
                    "labels": [f"{m['marker']} ({m['change']})" for m in selected],
                },
            )
            for a in range(0, len(ids), CHUNK):
                b = min(len(ids), a + CHUNK)
                array[a:b, :b] = r[np.ix_(ids[a:b], ids[:b])]
        coverage.append(dict(name=name, chrom=f"chr{chrom}", start=start, end=end))
    (out / "coverage.json").write_bytes(encode(coverage))
