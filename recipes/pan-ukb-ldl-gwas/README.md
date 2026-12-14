# LDL cholesterol associations and reference LD

Explore a Manhattan plot of [Pan-UKB](https://pan.ukbb.broadinstitute.org/downloads/)
LDL cholesterol associations and a triangular linkage disequilibrium (LD) track.
The large signals near APOE and SORT1 illustrate how nearby variants can share
an association signal. The example uses all 22 autosomes of GRCh37 (hg19).

The GWAS covers 400,223 participants in the Pan-UKB European ancestry analysis
of direct LDL, UK Biobank field 30780. Only summary statistics come from
Pan-UKB. The browser computes squared dosage correlations (r²) from a
[1000 Genomes Phase 3 European reference panel](https://doi.org/10.5281/zenodo.7768714)
of 489 people. Reference LD can differ from LD in the GWAS cohort.

## Build from scratch

Run from the root of this repository with [uv](https://docs.astral.sh/uv/)
and curl. Allow about 2.9 GB of downloads and 8 GB of free disk space for
inputs, unpacked files and outputs. No pre-existing data, cloud credentials,
GenomeSpy checkout or system installation of PLINK or Tabix is needed.

```sh
uv run --locked --script recipes/pan-ukb-ldl-gwas/scripts/prepare.py
```

The script checks five downloads against [provenance.json](provenance.json)
and reuses verified files. To check all 20 release files offline, run

```sh
uv run --locked --script recipes/pan-ukb-ldl-gwas/scripts/prepare.py --verify-only
```

NCBI replaces `gene2pubmed.gz` in place. For an exact v2 rebuild, keep the
verified 2026-12-14 file in `download/`. If NCBI has since updated the file,
a fresh checkout can still build a local preview with current label scores.

```sh
uv run --locked --script recipes/pan-ukb-ldl-gwas/scripts/prepare.py --current-pubmed
```

This option downloads the current table into `work/`, prints its checksum
and writes the preview to the usual `output/` directory. Only the PubMed
input and scored gene file can differ from v2. The other 19 files must
match exactly. The offline check always requires the pinned release.

## Preview

[The prototype](specs/overview.json) needs a GenomeSpy Core build with
[ordered aggregation](https://github.com/genome-spy/genome-spy/pull/837),
[expression-based Tabix windows](https://github.com/genome-spy/genome-spy/pull/838),
[pairwise statistics](https://github.com/genome-spy/genome-spy/pull/840),
[ranked matrix layout](https://github.com/genome-spy/genome-spy/pull/841)
and [decoded windows](https://github.com/genome-spy/genome-spy/pull/842).
These features are tracked in [GenomeSpy #836](https://github.com/genome-spy/genome-spy/issues/836).
Data preparation runs independently of Core.

With a compatible GenomeSpy checkout next to this repository, run the
following from the GenomeSpy checkout after installing its dependencies.
The dev server supports the byte-range requests used by Tabix.

```sh
mkdir -p private
ln -s "$PWD/../genomespy-dataset-recipes/recipes/pan-ukb-ldl-gwas" private/pan-ukb-ldl-gwas
npm -w @genome-spy/core run dev
```

Open the [local example](http://127.0.0.1:8080/?spec=private/pan-ukb-ldl-gwas/specs/overview.json).
Choose **APOE** or **SORT1**, or zoom over a peak. Follow the green lines
from irregularly spaced variants to their matrix columns. Hover over a cell
to inspect the pair, r² and the number of people with both genotypes called.

## What the recipe produces

The recipe retains common single-nucleotide variants with a usable EUR
association and matches their position and both alleles to the reference panel.
Swapping allele order leaves r² unchanged. Coordinates in the outputs are
zero-based, with exclusive ends. The plot displays one-based positions.

- `overview.arrow.gz` is a compressed Arrow IPC stream. It keeps all matched
  genome-wide significant associations, a seeded background sample and
  lead variants in the coarse LD levels. The vertical scale shows
  −log₁₀(p) on a symmetric log scale.
- `extra.tsv.gz` contains the remaining associations. Together the two layers
  show all matched variants at spans up to 2 Mb.
- `all.tsv.gz` contains the full panel of matched variants. Each `calls` string
  has one character per reference sample in PLINK sample order. The digits
  0–2 count copies of allele 1 and a period indicates a missing call.
- Seven numbered TSVs, from `524288.tsv.gz` to `128.tsv.gz`, keep the strongest
  association in each occupied bin of the named width in bases. Every
  genotype track and the extra associations use BGZF with a companion
  `.tbi` index.
- `refseq-hg19.tsv.gz` supplies [gene annotations](specs/genes.json).
  We map versioned hg19 RefSeq transcripts to NCBI Gene IDs using the
  hg19 `ncbiRefSeqLink` table. Overlapping transcripts with the same
  Gene ID, symbol, strand and chromosome share an exon union.

Label priority is the number of distinct PubMed IDs linked to that human
Gene ID in [NCBI Gene](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/gene-processing/geneftp/).
Genes without links get zero. These counts determine which labels fit
on screen and have no effect on association scores or LD.

## Interpretation and checks

The matrix shows selected marker pairs at wide zoom levels. Zoom to 10 kb
or less for every matched marker. The expression drops missing observations
per pair and leaves zero-variance pairs blank. LD is computed within each
chromosome. The three gene lanes can hide overlapping genes.

Preparation checks input fingerprints, sample order, BED layout, sorted
coordinates, overview schema, index coverage and representative genes and
variants. The accepted file fingerprints and validation results are in
[provenance.json](provenance.json).

## Data rights

See [RIGHTS.md](RIGHTS.md) for attribution and redistribution conditions.
