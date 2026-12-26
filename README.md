# GenomeSpy dataset recipes

Reproducible wrangling scripts and provenance for datasets used in
[GenomeSpy](https://genomespy.app/) examples.

> [!IMPORTANT]
> This repository contains recipes, not data. Inputs, intermediate files, and
> outputs stay in ignored directories and retain their upstream legal status.
> The repository's CC0 dedication never applies to data.

## Recipes

| Recipe | Use | Assembly | Specs |
| --- | --- | --- | --- |
| [`encode-k562-re2g`](recipes/encode-k562-re2g/) | Regulatory element–gene links | GRCh38 | Link and endpoint tracks |
| [`geo-gm12878-dpnii-hic`](recipes/geo-gm12878-dpnii-hic/) | Within-chromosome GM12878 Hi-C | hg19 | Zoomable SELL promoter contact map |
| [`nist-hg002-grch38-bam-slice`](recipes/nist-hg002-grch38-bam-slice/) | Indexed read-alignment slice | GRCh38 | BAM pileup |
| [`ascat-simulated-tumors-hg19`](recipes/ascat-simulated-tumors-hg19/) | Simulated allele-specific copy number | hg19 | Copy-number and purity/ploidy views |
| [`hcc1954-castle-severus-wakhan`](recipes/hcc1954-castle-severus-wakhan/) | Matched structural variants and copy number | GRCh38 | SV links and copy-number segments |
| [`hcc1954-wakhan-explorer`](recipes/hcc1954-wakhan-explorer/) | Interactive Wakhan cancer-genome exploration | GRCh38 | Linked SV, haplotype CN/depth, BAF and genes |
| [`tcga-brca-gdc-pik3ca-mutations`](recipes/tcga-brca-gdc-pik3ca-mutations/) | Recurrent PIK3CA protein changes in breast cancer | GRCh38 input; protein coordinates | Lollipop and protein-domain tracks |
| [`tcga-ov-firehose-gistic2`](recipes/tcga-ov-firehose-gistic2/) | Recurrent ovarian-cancer copy-number changes | hg19 | GISTIC scores and lesion intervals |
| [`dynseq-spi1-bqtl`](recipes/dynseq-spi1-bqtl/) | Allele-specific SPI1 model importance scores | GRCh38 | Nucleotide-resolution BigWig comparison |
| [`encode-atac-grch38`](recipes/encode-atac-grch38/) | Multi-file ATAC signal integration fixture | GRCh38 | SampleView-driven BigWig tracks |
| [`encode-h3k27ac-chip-seq-grch38`](recipes/encode-h3k27ac-chip-seq-grch38/) | Multi-file H3K27ac ChIP-seq integration fixture | GRCh38 | SampleView-driven BigWig tracks |
| [`encode-mouse-fetal-development-mm10`](recipes/encode-mouse-fetal-development-mm10/) | Tissue-specific regulatory activity during mouse fetal development | mm10 | Regional H3K27ac, expression metadata, genes, elements, and bookmark tour |
| [`encode-mouse-fetal-chromatin-mm10`](recipes/encode-mouse-fetal-chromatin-mm10/) | 256 fetal histone ChIP-seq tracks on mouse chromosome 1 | mm10 | Figwig with embedded typed metadata and navigation bookmarks |
| [`encode-mouse-fetal-chromhmm-mm10`](recipes/encode-mouse-fetal-chromhmm-mm10/) | 66 tissue-stage chromatin state profiles from mouse fetal ENCODE | mm10 | Indexed BigBed, SampleView metadata, and paper-linked bookmarks |
| [`ensembl-human-mouse-synteny`](recipes/ensembl-human-mouse-synteny/) | Ensembl Compara synteny blocks and UCSC cytobands | hg38 with mm10 or mm39 | Whole-genome comparison and block orientation |
| [`allen-dentate-gyrus-merfish`](recipes/allen-dentate-gyrus-merfish/) | MERFISH cell tables for section 38 and the full mouse brain | Section-local mm, Allen CCFv3 regions | Linked tissue and UMAP views |
| [`mcca-cell-line-atlas-mm10`](recipes/mcca-cell-line-atlas-mm10/) | Mouse cancer cell-line multi-omics atlas | mm10 | Metadata, copy ratios, mutations, expression, genes, and bookmark tour |
| [`depmap-cell-line-rna-seq`](recipes/depmap-cell-line-rna-seq/) | DepMap 24Q4 expression: 60 cell lines and 72 variable genes | Categorical display | Heatmap, both dendrograms, and cell-line annotations |
| [`refseq-lambda-phage-cds`](recipes/refseq-lambda-phage-cds/) | GenBank CDS annotations normalized for a compact phage genome | NC_001416.1 | Strand-directed gene map with piled-up product labels |

## Python dataset migration recipes

- [PBMC3k marker expression](recipes/scanpy-pbmc3k-marker-expression/): pinned preparation for five AnnData gallery examples.

- [P53 alignment](recipes/uniprot-p53-alignment/): exact historical MAFFT L-INS-i alignment from pinned UniProt-labelled source sequences.
- [TAL1 reference](recipes/ucsc-tal1-hg38-reference/): UCSC hg38 reference window and preserved example metadata.

- [RNF7 direct RNA](recipes/xpore-hek293t-rnf7-m6a/): reconciled existing v2 recipe for coverage, alignment events, and published m6Anet probabilities.

- [Historical LUAD export](recipes/cbioportal-tcga-luad-alterations/):
  preserved pyoncoprint source with its microbiome retraction warning.

- [Single-sample BRCA mutations](recipes/maftools-tcga-brca-mutations/):
  byte-preserving source for the rainfall example.

- [Synthetic mutation-impact reference](recipes/synthetic-mutation-impact/):
  the fictional reference window and periodic teaching scores.

- [HapMap associations](recipes/manhattanly-hapmap-associations/): exact historical
  source acquisition, output validation, and hosting manifest.
- [Airway source tables](recipes/bioconnector-airway-rnaseq/): exact source
  acquisition, paired analysis, and a validated review bundle.
- [RefSeq gene bodies](recipes/ucsc-refseq-gene-bodies/): reproducible hg19/hg38
  transcript collapse and output validation.
- [LAML oncoplot](recipes/maftools-tcga-laml-oncoplot/): six pinned inputs and
  independently reproduced combined plot tables.

## How recipes work

Each recipe keeps three durable records:

- `README.md`: purpose, rationale, commands, outputs, and limitations;
- `provenance.json`: release ID, exact inputs, and the last accepted run;
- `RIGHTS.md`: evidence and conditions for redistributing the data.

Scripts live under `scripts/`. Local GenomeSpy prototypes live under `specs/`
and load generated files with `../output/...` URLs. These ignored directories
make iteration ergonomic:

- `download/` — upstream inputs;
- `work/` — intermediate and temporary files;
- `output/` — final artifacts used by local specs.

Start with [the recipe guide](docs/recipe-guide.md). Data intended for public
hosting must also pass [the rights protocol](docs/rights-and-publication.md)
and follow the [hosted data layout](docs/storage-layout.md). Rights-cleared
outputs can be uploaded manually with the explicit, manifest-driven
[publishing tool](docs/publishing.md).

## AWS publishing quick start

Use a named, non-root AWS profile with temporary credentials and permissions
limited to listing the target bucket and reading and writing `datasets/*`.
Credentials and profile configuration belong under `~/.aws/`, never in this
repository. Authenticate using the configured IAM Identity Center profile:

```bash
aws sso login --profile genomespy-publisher
aws sts get-caller-identity --profile genomespy-publisher
```

Do not publish if the reported ARN ends in `:root`; see the
[AWS root-user best practices](https://docs.aws.amazon.com/IAM/latest/UserGuide/root-user-best-practices.html).
The publishing identity does not need `s3:DeleteObject`.

The managed dataset bucket is `genome-spy` in `eu-north-1`.

Copy the target template to the ignored local configuration file:

```bash
cp .genomespy-publish.example.toml .genomespy-publish.toml
```

The template records the production bucket, region, AWS profile, and expected
owner. It contains no credentials. Explicit command-line options still
override the selected target.

The smallest hosting-eligible release is
`tcga-brca-gdc-pik3ca-mutations`: two data artifacts totaling 1,260 bytes.
First verify its ignored local outputs and inspect the hosted state:

```bash
uv run --script \
  recipes/tcga-brca-gdc-pik3ca-mutations/scripts/prepare.py --verify-only

./tools/publish_dataset.py status tcga-brca-gdc-pik3ca-mutations
```

`status` is read-only and works without committed recipe changes. Before
`plan`, `publish`, or `verify`, commit the complete intended recipe change
yourself; the tool never creates commits. Preview the exact operation without
writing, then upload and verify:

```bash
./tools/publish_dataset.py plan tcga-brca-gdc-pik3ca-mutations
./tools/publish_dataset.py publish tcga-brca-gdc-pik3ca-mutations
./tools/publish_dataset.py verify tcga-brca-gdc-pik3ca-mutations
```

See the [full publishing guide](docs/publishing.md) for target configuration,
manifest, immutability, symlink, and public-verification details.

## Repository checks

Install [uv](https://docs.astral.sh/uv/) and run:

```bash
uv sync --locked
uv run python tools/check_repo.py
uv run ruff check .
uv run ruff format --check .
uv run --isolated --only-group dev python tools/typecheck.py
uv run pytest
```

The default environment includes the scientific dependencies required by the
analysis regression tests. Type checking uses only the `dev` group to keep
recipe-specific scientific libraries out of its import environment.

Python recipe entrypoints use PEP 723 metadata and run independently with
`uv run --script <path>`. Recipes with third-party dependencies also commit a
script lock and use `--locked`.

## Asking an agent

A useful request is:

> Add dataset xyz for a GenomeSpy example. Follow this repository's guidance,
> keep all data out of Git, record enough provenance to reproduce the accepted
> outputs, assess redistribution rights, and prototype specs with relative
> output URLs. Do not publish or change another repository unless requested.

The repository includes [agent instructions](AGENTS.md) and a focused
[example-development skill](.agents/skills/develop-genomespy-example/SKILL.md).

## License

All original repository-authored material—including wrangling scripts,
publishing tools, tests, documentation, and specs—is dedicated under
[CC0 1.0 Universal](LICENSES/CC0-1.0.txt). This dedication never licenses
datasets or third-party material. See [LICENSE-SCOPE.md](LICENSE-SCOPE.md).
