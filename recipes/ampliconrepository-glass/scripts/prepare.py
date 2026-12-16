# /// script
# requires-python = ">=3.12,<3.13"
# dependencies = []
# ///
"""Build GLASS sample, segment, SV and feature tables plus hg19 annotation tracks."""

import ast
import csv
import gzip
import hashlib
import io
import json
import math
import shutil
import tarfile
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "output"
RECORD = json.loads((ROOT / "provenance.json").read_text())
Row = tuple[str | int, ...]


def digest(path: Path) -> str:
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def fetch() -> None:
    for source in RECORD["sources"]:
        path = ROOT / source["path"]
        path.parent.mkdir(exist_ok=True)
        if not path.exists():
            temp = path.with_suffix(".part")
            with (
                urllib.request.urlopen(source["url"], timeout=120) as response,
                temp.open("wb") as target,
            ):
                shutil.copyfileobj(response, target)
            if digest(temp) != source["sha256"]:
                raise ValueError(f"Changed download: {path}")
            temp.replace(path)
        if digest(path) != source["sha256"]:
            raise ValueError(f"Changed input: {path}")


def write(name: str, fields: str, rows: list[Row]) -> None:
    buf = io.StringIO()
    writer = csv.writer(buf, delimiter="\t", lineterminator="\n")
    writer.writerow(fields.split())
    writer.writerows(rows)
    data = buf.getvalue().encode()
    if name.endswith(".gz"):
        data = gzip.compress(data, compresslevel=6, mtime=0)
    temp = OUT / (name + ".tmp")
    temp.write_bytes(data)
    expected = RECORD["outputs"].get(name)
    if expected and digest(temp) != expected["sha256"]:
        raise ValueError(f"Unexpected output: {name}")
    temp.replace(OUT / name)
    print(name, len(rows))


def annotations() -> dict[str, int]:
    # The last cytoband ends at the chromosome length.
    sizes: dict[str, int] = {}
    bands: list[Row] = []
    with gzip.open(ROOT / "download/cytoBand.txt.gz", "rt") as file:
        for line in file:
            chrom, band_start, band_end, band, stain = line.split()
            if int(band_start) != sizes.get(chrom, 0):
                raise ValueError(line)
            sizes[chrom] = int(band_end)
            bands.append((chrom, band_start, band_end, band, stain))
    write("bands.tsv", "chrom chromStart chromEnd name gieStain", bands)

    # Longest transcript per symbol/chromosome. Encode alternating intron
    # and exon lengths for GenomeSpy's flattenCompressedExons transform.
    genes: dict[tuple[str, str], Row] = {}
    with gzip.open(ROOT / "download/refGene.txt.gz", "rt") as file:
        for r in csv.reader(file, delimiter="\t"):
            symbol, chrom, strand = r[12], r[2], r[3]
            if chrom not in sizes:
                continue
            start, end = int(r[4]), int(r[5])
            length = end - start
            key = (symbol, chrom)
            if key in genes and int(genes[key][3]) >= length:
                continue
            prev = start
            exons = []
            for a, b in zip(
                r[9].strip(",").split(","), r[10].strip(",").split(","), strict=True
            ):
                exons.extend([str(int(a) - prev), str(int(b) - int(a))])
                prev = int(b)
            score = (
                10000000
                if symbol in {"EGFR", "CDKN2A", "PDGFRA", "CDK4", "MDM2", "PTEN"}
                else length
            )
            genes[key] = (symbol, chrom, start, length, strand, score, ",".join(exons))
    write(
        "genes.tsv.gz",
        "symbol chrom start length strand score exons",
        sorted(genes.values()),
    )
    return sizes


def structural_variants(
    files: dict[str, str], samples: set[str], sizes: dict[str, int]
) -> Counter[str]:
    """Check each summary adjacency against its AA graph, in either direction."""
    graphs = {
        Path(path).name.removesuffix("_graph.txt"): text
        for path, text in files.items()
        if path.endswith("_graph.txt")
    }
    # Match the hg19 locus axis (chr2 precedes chr10).
    rank = {f"chr{c}": i for i, c in enumerate([*range(1, 23), "X", "Y"])}
    links: list[Row] = []
    seen = set()
    for path, text in files.items():
        if not path.endswith("_SV_summary.tsv"):
            continue
        key = Path(path).name.removesuffix("_SV_summary.tsv")
        sample, amplicon = key.rsplit("_", 1)
        if sample not in samples:
            raise ValueError(key)
        edges = set()
        for line in graphs.pop(key).splitlines():
            if line.startswith("discordant"):
                fields = line.split("\t")
                edges.add((tuple(sorted(fields[1].split("->"))), int(fields[3])))
        for i, row in enumerate(csv.DictReader(io.StringIO(text), delimiter="\t"), 1):
            ends: list[tuple[str, int, str]] = []
            vertices = []
            for j, strand in zip(("1", "2"), row["orientation"], strict=True):
                contig = row["chrom" + j]
                pos = int(row["pos" + j])
                chrom = "chr" + contig
                if strand not in "+-" or not 0 <= pos < sizes[chrom]:
                    raise ValueError((key, row))
                vertices.append(f"{contig}:{pos}{strand}")
                # Anchor the link at the interbase edge of the retained base.
                ends.append((chrom, pos + int(strand == "+"), strand))
            pair = tuple(sorted(vertices))
            support = int(row["read_support"])
            if (pair, support) not in edges or (sample, pair) in seen:
                raise ValueError((key, row))
            seen.add((sample, pair))
            # Move the strand with its boundary so each foot keeps its direction.
            left, right = sorted(ends, key=lambda end: (rank[end[0]], end[1]))
            links.append(
                (
                    sample,
                    f"{amplicon}.{i}",
                    *left,
                    *right,
                    row["sv_type"],
                    support,
                    row["features"],
                    left[2] + right[2],
                    row["homology_length"],
                )
            )
    if graphs or len(links) != 907:
        raise ValueError("Incomplete SV summaries or unmatched graphs")
    write(
        "structural-variants.tsv.gz",
        "sample junction chrom1 pos1 strand1 chrom2 pos2 strand2 "
        "svType reads features orientation homologyLength",
        sorted(links),
    )
    return Counter(str(link[0]) for link in links)


def trajectories(grouped: dict[str, list[dict[str, str]]]) -> dict[str, str]:
    """Assign the same primary-to-recurrence comparison to both samples."""
    pairs: dict[str, dict[str, str]] = defaultdict(dict)
    for sample, rows in grouped.items():
        source, site, number, visit, _ = sample.split("-", 4)
        case = f"{source}-{site}-{number}"
        if visit in pairs[case]:
            raise ValueError(f"Duplicate visit: {sample}")
        positive = any(row["Classification"] == "ecDNA" for row in rows)
        pairs[case][visit] = "Positive" if positive else "Negative"

    result = {}
    for case, visits in pairs.items():
        if set(visits) == {"R1", "R2"}:
            result[case] = "No primary"
        elif set(visits) in ({"TP", "R1"}, {"TP", "R2"}):
            recurrence = visits["R1"] if "R1" in visits else visits["R2"]
            result[case] = f"{visits['TP']} to {recurrence}"
        else:
            raise ValueError(f"Unexpected visit pair: {case}")
    return result


def main() -> None:
    fetch()
    OUT.mkdir(exist_ok=True)
    sizes = annotations()
    order = list(sizes)
    # Read selected tables and graph text without unpacking archive paths.
    files = {}
    with tarfile.open(ROOT / "download/glass.tar.gz", "r|gz") as archive:
        for member in archive:
            if member.name.endswith(
                (
                    "aggregated_results.csv",
                    "_CNV_CALLS.bed",
                    "_intervals.bed",
                    "_SV_summary.tsv",
                    "_graph.txt",
                )
            ):
                stream = archive.extractfile(member)
                if stream:
                    files[member.name.removeprefix("results/")] = stream.read().decode()
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in csv.DictReader(io.StringIO(files["aggregated_results.csv"])):
        if row["Reference version"] != "GRCh37":
            raise ValueError(row["Sample name"])
        grouped[row["Sample name"]].append(row)
    if (
        len(grouped) != 140
        or len([p for p in files if p.endswith("_CNV_CALLS.bed")]) != 140
    ):
        raise ValueError("Incomplete GLASS sample set")

    trajectory = trajectories(grouped)
    counts = structural_variants(files, set(grouped), sizes)
    samples: list[Row] = []
    segments: list[Row] = []
    intervals: list[Row] = []
    coverage = []
    autosomes = {f"chr{i}" for i in range(1, 23)}
    for sample, rows in sorted(grouped.items()):
        path = f"samples/{sample}/{sample}_CNV_CALLS.bed"
        if {r["CNV BED file"] for r in rows} != {path}:
            raise ValueError(sample)
        last: dict[str, int] = {}
        bases = 0
        calls: list[Row] = []
        for line in files[path].splitlines():
            contig, a, b, source, cn = line.split()
            chrom = "chr" + contig
            if chrom not in sizes:
                continue
            start, end = int(a), int(b)
            if not (
                source == "CNVkit"
                and last.get(chrom, 0) <= start < end <= sizes[chrom]
                and 0 <= float(cn) < math.inf
            ):
                raise ValueError((sample, line))
            last[chrom] = end
            if chrom in autosomes:
                bases += end - start
            calls.append((sample, chrom, start, end, cn))
        fraction = bases / sum(sizes[c] for c in autosomes)
        if fraction < 0.90 or not autosomes <= last.keys():
            raise ValueError((sample, fraction))
        coverage.append(fraction)
        segments.extend(sorted(calls, key=lambda r: (order.index(str(r[1])), r[2])))

        # NA is a placeholder for an analyzed sample with no feature.
        features = [r for r in rows if r["Classification"] != "NA"]
        if len({r["Feature ID"] for r in features}) != len(features):
            raise ValueError(sample)
        for r in features:
            fid = r["Feature ID"]
            # Two terminal BED ends exceed hg19 by one base. Compare raw
            # locations with the CSV and clip only the exported ends.
            locations = []
            for line in files[r["Feature BED file"]].splitlines():
                contig, a, b = line.split()[:3]
                chrom = "chr" + contig
                if (
                    not fid.startswith(sample + "_")
                    or not 0 <= int(a) < int(b) <= sizes[chrom] + 1
                ):
                    raise ValueError(fid)
                locations.append(f"{contig}:{a}-{b}")
                intervals.append(
                    (
                        sample,
                        chrom,
                        int(a),
                        min(int(b), sizes[chrom]),
                        r["Classification"],
                        fid.removeprefix(sample + "_"),
                        r["Filter flag"],
                        ", ".join(ast.literal_eval(r["Oncogenes"])),
                    )
                )
            if not locations or sorted(locations) != sorted(
                ast.literal_eval(r["Location"])
            ):
                raise ValueError(fid)
        classes = {r["Classification"] for r in features}
        source, site, number, visit, _ = sample.split("-", 4)
        case = f"{source}-{site}-{number}"
        kind = {"TP": "Primary", "R1": "Recurrence 1", "R2": "Recurrence 2"}[visit]
        samples.append(
            (
                sample,
                f"{case}-{visit}",
                source,
                case,
                kind,
                "Yes" if "ecDNA" in classes else "No",
                trajectory[case],
                "Yes" if "BFB" in classes else "No",
                "Yes" if "Linear" in classes else "No",
                "Yes" if "Complex-non-cyclic" in classes else "No",
                "Yes" if "FAN" in classes else "No",
                "Yes" if features else "No",
                len({r["AA amplicon number"] for r in features}),
                len(features),
                sum(r["Filter flag"] == "LowCN" for r in features),
                counts[sample],
                max(calls, key=lambda r: float(r[4]))[4],
            )
        )
    if len({r[1] for r in samples}) != len(samples):
        raise ValueError("Ambiguous display names")
    print("Autosomal fractions", min(coverage), max(coverage))
    write(
        "samples.tsv",
        "sample label source caseId visit ecDNA ecDNATrajectory BFB linear complex "
        "FAN anyAmplicon amplicons features lowCN svCount maxCN",
        samples,
    )
    write("copy-number-segments.tsv.gz", "sample chrom start end cn", segments)
    write(
        "amplicons.tsv.gz",
        "sample chrom start end classification featureId flag oncogenes",
        sorted(intervals),
    )


if __name__ == "__main__":
    main()
