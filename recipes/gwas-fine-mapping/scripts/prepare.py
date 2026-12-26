# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = [
#   "numpy==2.4.6", "scipy==1.17.1", "rdata==1.1.0", "h5py==3.16.0",
#   "pysam==0.24.0", "pyarrow==24.0.0", "py2bit==1.0.1",
#   "lz4==4.4.5", "zarr==3.1.3", "openpyxl==3.1.5"
# ]
# ///
"""Build genome-wide association studies for GWAS Viewer."""

import argparse
import gzip
import hashlib
import json
import shutil
import tempfile
from pathlib import Path
from typing import Any

from studies import arabidopsis, cereals, geuvadis, human, mage, pan_ukb, plink
from studies.files import META, ROOT, digest, encode, fetch

PANELS = (
    "rice-salt",
    "temperate-rice",
    "wheat",
    "rice",
    "fly",
    "arabidopsis",
    "arabidopsis-rainfall",
    "mage",
    "ukb-susie",
    "geuvadis",
)
HUMAN = {"mage", "ukb-susie", "geuvadis"}
OUTPUT = ROOT / "output"


def label_digest(path: Path) -> str:
    """Ignore only the fields derived from the two changing NCBI tables."""
    with gzip.open(path, "rb") as stream:
        if path.name == "genes.json.bgz":
            genes = json.load(stream)
            field = "description" if path.parent.name == "rice" else "score"
            for gene in genes:
                del gene[field]
            return hashlib.sha256(encode(genes)).hexdigest()

        header = next(stream)
        column = header.split(b"\t").index(b"score")
        result = hashlib.sha256(header)
        for line in stream:
            row = line.split(b"\t")
            del row[column]
            result.update(b"\t".join(row))
        return result.hexdigest()


def fingerprint(folder: Path, *, current_labels: bool = False) -> dict[str, Any]:
    """Include nested Zarr chunk keys and companion indexes in a compact digest."""
    files = sorted(p for p in folder.rglob("*") if p.is_file())
    tree = hashlib.sha256()
    for p in files:
        relative = p.relative_to(folder).as_posix()
        label = current_labels and relative == "genes.json.bgz"
        sha = label_digest(p) if label else digest(p)
        tree.update(f"{sha}  {relative}\n".encode())
    return dict(
        path=f"output/{folder.name}",
        files=len(files),
        bytes=sum(p.stat().st_size for p in files),
        treeSha256=tree.hexdigest(),
    )


def build(name: str, out: Path, genes: list[dict[str, Any]], cache: bool) -> None:
    catalog = ROOT / "catalog" / name
    example = json.loads((catalog / "example.json").read_bytes())
    match name:
        case "temperate-rice" | "wheat" | "rice-salt":
            cereals.prepare(name, out)
        case "rice" | "fly":
            plink.prepare(name, out)
        case "arabidopsis" | "arabidopsis-rainfall":
            arabidopsis.prepare(name, out)
        case "mage":
            mage.prepare(out, genes)
        case "geuvadis":
            example["effects"] = geuvadis.prepare(out, genes)
        case "ukb-susie":
            pan_ukb.prepare(out, genes, cache)
            if cache:
                example["source"] = "zarr"
        case _:
            raise ValueError(f"Unknown study {name}")
    (out / "example.json").write_bytes(encode(example))
    shutil.copyfile(catalog / "about.html", out / "about.html")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study", nargs="?", choices=(*PANELS, "all"), default="all")
    parser.add_argument(
        "--zarr", action="store_true", help="Include and enable the local Pan-UKB cache"
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Check existing output fingerprints without downloading",
    )
    parser.add_argument(
        "--current-labels",
        action="store_true",
        help="Allow updated NCBI citation counts or rice descriptions for local use",
    )
    args = parser.parse_args()
    panels = PANELS if args.study == "all" else (args.study,)
    if args.zarr and "ukb-susie" not in panels:
        parser.error("--zarr requires ukb-susie or all")
    if args.current_labels and args.study not in {"rice", "all", *HUMAN}:
        parser.error("--current-labels applies only to rice and human builds")
    if args.verify:
        for name in panels:
            key = "ukb-zarr" if name == "ukb-susie" and args.zarr else name
            expected = META["outputs"][key]
            labels = args.current_labels and "withoutLabelsSha256" in expected
            field = "withoutLabelsSha256" if labels else "treeSha256"
            actual = fingerprint(OUTPUT / name, current_labels=labels)
            if actual["treeSha256"] != expected[field]:
                raise ValueError(f"Output differs from the accepted build for {key}")
        for shared in [
            "about.css",
            *(["refseq-hg19.tsv.bgz"] if HUMAN.intersection(panels) else []),
        ]:
            labels = args.current_labels and shared == "refseq-hg19.tsv.bgz"
            field = "withoutLabelsSha256" if labels else "sha256"
            checksum = label_digest if labels else digest
            if checksum(OUTPUT / shared) != META["outputs"][shared][field]:
                raise ValueError(f"Unexpected {shared}")
        print("Verified", *panels)
        if args.current_labels:
            print("Excluded NCBI citation scores and rice descriptions.")
        return
    work = ROOT / "work"
    work.mkdir(exist_ok=True)
    OUTPUT.mkdir(exist_ok=True)
    shutil.copyfile(ROOT / "catalog/about.css", OUTPUT / "about.css")
    genes: list[dict[str, Any]] = []
    for name in panels:
        groups = {name}
        if name in {"arabidopsis", "arabidopsis-rainfall"}:
            groups.add("1001-genomes")
        if name in {"rice-salt", "temperate-rice"}:
            groups.add("rice-refseq")
        if name in {"geuvadis", "mage"}:
            groups.add("phase3")
        if name in HUMAN and not genes:
            groups.add("human")
        if name == "ukb-susie" and args.zarr:
            groups.add("zarr")
        for source in META["sources"]:
            if source["panel"] in groups:
                fetch(source, current_labels=args.current_labels)
        with tempfile.TemporaryDirectory(dir=work) as directory:
            tmp = Path(directory)
            if "human" in groups:
                path = tmp / "refseq-hg19.tsv.bgz"
                genes = human.refseq(path)
                path.replace(OUTPUT / path.name)
            out = tmp / name
            out.mkdir()
            build(name, out, genes, args.zarr)
            # Replace a completed study as a unit so old cache files cannot linger.
            dest = OUTPUT / name
            previous = tmp / "previous"
            if dest.exists():
                if dest.is_symlink() or not (dest / "example.json").is_file():
                    raise ValueError(f"Expected a generated study in {dest}")
                dest.rename(previous)
            try:
                out.rename(dest)
            except OSError:
                if previous.exists():
                    previous.rename(dest)
                raise
            print(name, fingerprint(dest), flush=True)


if __name__ == "__main__":
    main()
