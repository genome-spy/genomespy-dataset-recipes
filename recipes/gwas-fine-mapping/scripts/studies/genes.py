"""Read GFF3 gene models and encode exon gaps and widths for GenomeSpy."""

import csv
import gzip
from collections import defaultdict
from typing import Any
from urllib.parse import unquote

from .files import DATA

TAIR10 = dict(
    zip("12345", [30427671, 19698289, 23459830, 18585056, 26975502], strict=True)
)


def annotations(panel: str) -> tuple:
    order, filename = {
        "rice": ([str(i) for i in range(1, 13)], "Oryza_sativa.IRGSP-1.0.60.gff3.gz"),
        "temperate-rice": ([str(i) for i in range(1, 13)], "rice-refseq.gff.gz"),
        "wheat": (
            [str(i) + arm for i in range(1, 8) for arm in "ABD"],
            "wheat-iwgsc.gff.gz",
        ),
        "fly": (
            ["2L", "2R", "3L", "3R", "4", "X"],
            "Drosophila_melanogaster.BDGP6.46.113.gff3.gz",
        ),
        "arabidopsis-rainfall": (
            list("12345"),
            "Araport11_GFF3_genes_transposons.20230105.gff.gz",
        ),
        "arabidopsis": (list("12345"), "TAIR10.62.gff3.gz"),
    }[panel]
    tair = panel == "arabidopsis-rainfall"
    arabidopsis = panel == "arabidopsis"
    descriptions = {}
    if panel == "rice":
        with gzip.open(
            DATA / "Oryza_sativa.gene_info.gz", "rt", encoding="utf-8"
        ) as stream:
            for r in csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
                if r[0] == "39947" and r[3].startswith("OSNPB_"):
                    num = r[3].removeprefix("OSNPB_")
                    descriptions[f"Os{num[:2]}g{num[2:]}"] = r[8]
    # RefSeq names chromosomes by accession. Read the mapping from region rows.
    refseq = panel == "temperate-rice"
    chromosomes = {}
    sizes = {}
    genes: dict[str, dict[str, Any]] = {}
    transcripts = defaultdict(list)
    exons = defaultdict(list)
    canonical = {}
    kinds = {"gene"}
    if arabidopsis:
        kinds |= {"ncRNA_gene", "pseudogene", "transposable_element_gene"}
    if tair:
        sizes = TAIR10.copy()
    with gzip.open(
        DATA / filename,
        "rt",
        encoding="utf-8",
        errors="surrogateescape" if tair else "strict",
    ) as stream:
        for line in stream:
            if tair and not line.startswith("Chr"):
                # The pinned TAIR file wraps four free-text Notes onto a second line.
                continue
            if line.startswith("##sequence-region"):
                _, c, _, n = line.split()
                sizes[c] = int(n)
            if line.startswith("#"):
                continue
            c, source, kind, left, right, _, strand, _, fields = line.rstrip().split(
                "\t"
            )
            if tair:
                c = c.removeprefix("Chr")
            if refseq:
                if kind == "region":
                    region = dict(
                        p.split("=", 1) for p in fields.split(";") if "=" in p
                    )
                    name = region.get("chromosome")
                    if name in order:
                        chromosomes[c] = name
                        sizes[name] = sizes[c]
                    continue
                c = chromosomes.get(c, "")
            if panel == "wheat" and source != "IWGSC":
                continue
            if c not in order or (
                kind not in kinds
                and kind not in {"mRNA", "exon"}
                and not (arabidopsis and "tag=Ensembl_canonical" in fields)
            ):
                continue
            attr = dict(p.split("=", 1) for p in fields.split(";") if "=" in p)
            start, end = int(left) - 1, int(right)
            if not 0 <= start < end <= sizes[c]:
                raise ValueError(line)
            if kind in kinds:
                if refseq and attr.get("gene_biotype") != "protein_coding":
                    continue
                if panel == "wheat" and attr.get("logic_name") != "iwgsc_high_conf":
                    continue
                locus = (
                    attr["ID"] if tair else attr["gene"] if refseq else attr["gene_id"]
                )
                label = unquote(attr.get("Name", ""))
                description = descriptions.get(
                    locus, unquote(attr.get("description", ""))
                )
                if arabidopsis:
                    label = label or locus
                    description = description.split(" [Source:")[0] or attr["biotype"]
                if refseq or panel == "wheat":
                    # Retain mapping facts and IDs only. Omit third-party prose.
                    label = locus
                    description = (
                        "RefSeq protein-coding gene"
                        if refseq
                        else "IWGSC high-confidence gene"
                    )
                if tair:
                    label = unquote(attr.get("symbol", "")) or locus
                    description = unquote(attr.get("Note", ""))
                    (label + description).encode("utf-8")
                named = label and (not (arabidopsis or tair) or label != locus)
                genes[attr["ID"]] = dict(
                    chrom="chr" + c,
                    start=start,
                    length=end - start,
                    symbol=label,
                    locus=locus,
                    strand=strand,
                    score=end - start + (100000 if named else 0),
                    description=description,
                )
            elif arabidopsis and "tag=Ensembl_canonical" in fields:
                canonical[attr["Parent"]] = attr["ID"]
            elif kind == "mRNA":
                transcripts[attr["Parent"]].append(attr["ID"])
            else:
                for parent in attr["Parent"].split(","):
                    exons[parent].append((start, end))
    # Use one transcript per gene. Encode the gap then width of each exon.
    if tair:
        genes = {k: g for k, g in genes.items() if transcripts[k]}
    for key, gene in genes.items():
        ids = [canonical[key]] if arabidopsis else transcripts[key]
        isoforms = [sorted(exons[t]) for t in ids]
        best = max(isoforms, key=lambda xs: sum(b - a for a, b in xs), default=[])
        if (arabidopsis or tair or refseq or panel == "wheat") and not best:
            raise ValueError(f"No exons for {key}")
        cursor = gene["start"]
        parts = []
        for a, b in best:
            if a < cursor or b > gene["start"] + gene["length"]:
                raise ValueError(key)
            parts.extend([a - cursor, b - a])
            cursor = b
        gene["exons"] = ",".join(map(str, parts))
    return {k: sizes[k] for k in order}, list(genes.values())
