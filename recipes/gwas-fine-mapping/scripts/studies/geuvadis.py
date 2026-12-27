"""Refit ERAP2, retaining full-resolution effects separately from LD display bins."""

import gzip
import tarfile
from contextlib import ExitStack
from pathlib import Path
from typing import Any

import numpy as np  # type: ignore[import-not-found]
import py2bit  # type: ignore[import-not-found]
import pyarrow as pa  # type: ignore[import-not-found]
import pysam  # type: ignore[import-not-found]

from .files import DATA, encode
from .human import check_phase3, index_tracks, overlaps, overview
from .regression import effects, regress

LEVELS = (128, 512, 2048, 8192, 32768, 131072, 524288)


def participants(prefix: Path) -> list[str]:
    with Path(f"{prefix}.fam").open(encoding="utf-8") as f:
        return [r.split()[1] for r in f]


def phenotype(samples: list[str]) -> tuple[list[int], np.ndarray]:
    with gzip.open(DATA / "expression.txt.gz", "rt", encoding="utf-8") as f:
        ids = next(f).split()[4:]
        values = next(r for r in f if r.startswith("ENSG00000164308.")).split()[4:]
    by_id = dict(zip(ids, values, strict=True))
    ix = [i for i, k in enumerate(samples) if k in by_id]
    if len(ix) != 344 or len(ids) != len(by_id) or len(samples) != len(set(samples)):
        raise ValueError("Check ERAP2 cohort and duplicates")
    y = np.log1p([float(by_id[samples[i]]) for i in ix])
    return ix, y


def chromosome(
    prefix: Path,
    k: int,
    ix: list[int],
    n: int,
    y: np.ndarray,
    sequence: str,
    offset: int,
    genes: list[dict[str, Any]],
    tracks: dict[str, Any],
) -> tuple[Any, Any, int]:
    stride = (n + 3) // 4
    bed = np.memmap(f"{prefix}.bed", mode="r", dtype="u1")
    if bed[:3].tobytes() != b"\x6c\x1b\x01":
        raise ValueError("Expected marker-major PLINK BED")
    packed = bed[3:].reshape(-1, stride)
    starts, markers, pairs, indices = [], [], [], []
    with Path(f"{prefix}.bim").open(encoding="utf-8") as stream:
        for i, row in enumerate(stream):
            chrom, marker, _, pos, a, b = row.split()
            if int(chrom) != k or not 1 <= int(pos) <= len(sequence):
                raise ValueError("Invalid BIM location")
            if {a, b} <= set("ACGT") and a != b:
                starts.append(int(pos) - 1)
                markers.append(marker)
                pairs.append(a + b)
                indices.append(i)
    if i + 1 != len(packed):
        raise ValueError("BIM and BED lengths disagree")

    # PLINK 01 is missing. Test only complete, variable dosages of A1.
    calls = np.empty((len(indices), len(y)), dtype="u1")
    keep = np.zeros(len(indices), bool)
    stats = np.empty((4, len(indices)))
    dosage = np.array([2, 3, 1, 0], "u1")
    shifts = np.arange(0, 8, 2, dtype="u1")
    for j in range(0, len(indices), 8192):
        chunk = slice(j, j + 8192)
        x = calls[chunk]
        codes = (packed[indices[chunk], :, None] >> shifts) & 3
        x[:] = dosage[codes.reshape(len(x), -1)[:, ix]]
        valid = (x.max(1) < 3) & (x.max(1) > x.min(1))
        keep[chunk] = valid
        if valid.any():
            stats[:, j + np.flatnonzero(valid)] = regress(
                x[valid], y, np.empty((0, len(y)))
            )
    ids = np.flatnonzero(keep)
    bp = np.array(starts, dtype="<i4")[ids]
    if not len(bp) or np.any(np.diff(bp) < 0):
        raise ValueError(f"Check marker order on chr{k}")
    t, score, beta, se = stats[:, ids]
    labels = overlaps(genes, f"chr{k}", bp)
    changes = []
    for i in ids:
        ref = sequence[starts[i]].upper()
        a, b = pairs[i]
        changes.append(
            f"{ref} > {b if a == ref else a}"
            if ref in pairs[i]
            else f"Unresolved ({a}/{b})"
        )

    # Preserve the first maximum per genomic bin, independently of the fit.
    show = (score >= 5) | (np.random.default_rng(k).random(len(ids)) < 0.035)
    selected = np.zeros((len(ids), len(LEVELS)), bool)
    for col, width in enumerate(LEVELS):
        bins = bp // width
        first = np.r_[0, np.flatnonzero(np.diff(bins)) + 1]
        top = np.maximum.reduceat(score, first)
        winners = np.flatnonzero(
            score == np.repeat(top, np.diff(np.r_[first, len(bp)]))
        )
        winners = winners[np.r_[True, np.diff(bins[winners]) != 0]]
        selected[winners, col] = True
        if width >= 8192:
            show[winners] = True

    # The worker receives only the coarsest winners, in the same donor order.
    coarse = np.flatnonzero(selected[:, -1])
    dosages = pa.FixedSizeListArray.from_arrays(
        pa.array(calls[ids[coarse]].ravel()), len(y)
    )
    overview_scores = score.astype("<f4")
    ld = pa.table(
        {
            "chrom": [f"chr{k}"] * len(coarse),
            "marker": [markers[ids[j]] for j in coarse],
            "start": bp[coarse],
            "offset": np.full(len(coarse), offset, "<u4"),
            "chromSize": np.full(len(coarse), len(sequence), "<u4"),
            "score": overview_scores[coarse],
            "odd": np.full(len(coarse), k % 2, "u1"),
            "dosage": dosages,
        }
    )

    # Reuse the indexed genotype rows for both old and new displays.
    location = f"\t{k % 2}\t{offset}\t{len(sequence)}\n".encode()
    calls += 48
    for j, i in enumerate(ids):
        x = starts[i]
        key = f"chr{k}\t{x}\t{x + 1}\t{markers[i]}\t".encode()
        row = key + calls[i].tobytes()
        note = f"\t{labels[j]}\t{changes[j]}".encode()
        test = row + f"\t{t[j]}\t{pairs[i]}".encode() + note
        # Match the score precision in the displayed Manhattan layers.
        value = str(float(overview_scores[j])) if show[j] else f"{score[j]:.9g}"
        suffix = b"\t" + value.encode() + location
        tracks["all"].write(test + suffix)
        tracks["effects"].write(test + f"\t{beta[j]:.17g}\t{se[j]:.17g}\n".encode())
        if not show[j]:
            tracks["extra"].write(key + f"{value}\t{k % 2}".encode() + note + b"\n")
        for col in selected[j].nonzero()[0]:
            tracks[str(LEVELS[col])].write(row + suffix)
    print("GEUVADIS", k, len(ids), flush=True)
    table = overview(
        k, bp, score, labels, changes, show, [markers[i] for i in ids[show]]
    )
    return table, ld, len(ids)


def index_display(path: Path) -> None:
    """Keep the original TBI and add a compact CSI for regional display reads."""
    index = str(path) + ".csi"
    pysam.tabix_index(str(path), preset="bed", min_shift=17, csi=True)
    with (
        pysam.TabixFile(str(path), index=index) as csi,
        pysam.TabixFile(str(path)) as tbi,
    ):
        if csi.contigs != tbi.contigs:
            raise ValueError(f"Different chromosomes in CSI for {path.name}")
        for chrom in tbi.contigs:
            # Include a real marker even when the first CSI bin is empty.
            start = int(next(tbi.fetch(chrom)).split("\t")[1])
            region = (chrom, start, start + 131073)
            if list(csi.fetch(*region)) != list(tbi.fetch(*region)):
                raise ValueError(f"CSI mismatch on {chrom} for {path.name}")


def prepare(out: Path, genes: list[dict[str, Any]]) -> dict[str, Any]:
    with tarfile.open(DATA / "panel.tgz") as archive:
        members = [
            m
            for m in archive
            if m.isfile() and m.name.startswith("1000G_EUR_Phase3_plink/1000G.EUR.QC.")
        ]
        archive.extractall(out.parent, members=members, filter="data")
    panel = out.parent / "1000G_EUR_Phase3_plink"
    samples = participants(panel / "1000G.EUR.QC.1")
    ix, y = phenotype(samples)
    check_phase3([samples[i] for i in ix])
    fields = {
        "all": "calls\tt\talleles\tgenes\tchange",
        "extra": "score\todd\tgenes\tchange",
    }
    fields["effects"] = fields["all"] + "\tbeta\tse"
    display = "\tscore\todd\toffset\tchromSize"
    fields["all"] += display
    fields.update({str(width): "calls" + display for width in LEVELS})
    ld_tables = []
    offset = 0
    tables = []
    count = 0
    with ExitStack() as stack:
        reference = py2bit.open(str(DATA / "hg19.2bit"))
        stack.callback(reference.close)
        tracks = {}
        for name, tail in fields.items():
            mode = "wb3" if name == "effects" else "wb1"
            target = stack.enter_context(
                pysam.BGZFile(str(out / f"{name}.tsv.bgz"), mode)
            )
            target.write(f"#chrom\tstart\tend\tmarker\t{tail}\n".encode())
            tracks[name] = target
        for k in range(1, 23):
            prefix = panel / f"1000G.EUR.QC.{k}"
            if participants(prefix) != samples:
                raise ValueError("Genotype sample order changed")
            sequence = reference.sequence(f"chr{k}")
            table, ld, n = chromosome(
                prefix,
                k,
                ix,
                len(samples),
                y,
                sequence,
                offset,
                genes,
                tracks,
            )
            tables.append(table)
            ld_tables.append(ld)
            offset += len(sequence)
            count += n
    if count != 9987213:
        raise ValueError("Unexpected number of complete GEUVADIS markers")
    points = index_tracks(out, tables, list(fields))
    for key in ("extra", "all", *LEVELS[:-1]):
        index_display(out / f"{key}.tsv.bgz")

    ld_overview = pa.concat_tables(ld_tables).combine_chunks()
    if len(ld_overview) != 5180 or offset != 2881033286:
        raise ValueError("Check LD overview coverage and assembly")
    with (
        gzip.GzipFile(out / "markers.arrow.bgz", "wb", mtime=0) as f,
        pa.ipc.new_stream(f, ld_overview.schema) as arrow,
    ):
        arrow.write_table(ld_overview)
    (out / "study.json").write_bytes(
        encode(dict(samples=len(ix), variants=count, overview=points))
    )
    return effects(y, "ln(1 + RPKM)")
