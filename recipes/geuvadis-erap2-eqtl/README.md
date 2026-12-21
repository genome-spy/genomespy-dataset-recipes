# GWAS and LD for ERAP2 expression

Why do so many variants near ERAP2 show similar associations with its
expression? [Explore the peak on chromosome 5](specs/overview.json) and
compare it with the blocks of correlated variants below the Manhattan plot.
GEUVADIS and the 1000 Genomes Project share donors, so the association scan
and the linkage disequilibrium (LD) calculation can use the same 344 people.

## Prepare

From the repository root, run the following command with uv, curl and a
C compiler for py2bit. Allow about 6 GB of free space.

```sh
uv run --locked --script recipes/geuvadis-erap2-eqtl/scripts/prepare.py
```

The script downloads five public inputs (about 1.2 GB), verifies their
checksums and builds all 20 files in `output/`, including the gene track
and nine Tabix indexes. It checks each file's size and SHA-256 against
[provenance.json](provenance.json) and queries the ERAP2 region in every
indexed table.

Repeat the command to rebuild using verified downloads. Add `--verify-only`
to check existing outputs without fetching inputs or rebuilding.

## Explore

Serve just `specs/` and `output/` as sibling directories over HTTP with
byte range support. Load `specs/overview.json` in a GenomeSpy build with
[worker execution](https://github.com/genome-spy/genome-spy/blob/master/docs/api/worker-execution.md),
the Arrow reader and the Tabix source. The Core ES browser bundle includes
the worker. Serve the entire `dist/bundle` directory so it can load.

- Move the −log₁₀(p) cutoff to highlight associations in light blue.
  The cutoff leaves the variants used for LD unchanged.
- Zoom out to compare ERAP2 with the rest of the autosomes. The overview
  loads independently of the LD matrix. Zoom in to see individual variants
  and gene models.
- Follow the curved lines from genomic positions to evenly spaced matrix
  columns. Hover over a cell to see the two variant IDs and their r².

## How to read the spec

Start with the four views in `vconcat`. They share the genomic x axis.
The Manhattan plot uses one `variants` template for the overview and
regional detail. The overview loads at startup even when only the regional
data are visible. Both datasets already include the markers selected for
LD at their respective zoom levels, so the plot draws each marker from
just one dataset.

The top-level transforms choose a genotype file based on the visible span.
At wide spans they keep the strongest association in each bin. At 10 kb
or less, the input includes all tested variants in the window.

The top-level `"execution": "worker"` runs variant selection and
`pearsonR2Matrix` in one web worker. Tabix reads stay on the main thread.
The Manhattan plot runs on the main thread so the cutoff can change
independently of LD. The variant links and LD matrix also run there
because they expand arrays with `flatten`, which the worker does not support.

For each chromosome, the matrix stores each squared correlation once.
Row `i` starts at `i * (i + 1) / 2` and contains `i + 1` values. The
`ld` view draws each row as a raster tile and passes both marker IDs and
the cell value to the standard tooltip.

## Data and methods

The script matches [GEUVADIS lymphoblastoid cell expression](https://doi.org/10.5281/zenodo.15596289)
to European Phase 3 genotypes in the [S-LDSC reference files](https://doi.org/10.5281/zenodo.7768714).
For each complete, polymorphic, biallelic autosomal SNP it tests the
association between BIM A1 dosage and log(1 + ERAP2 RPKM) with a two-sided
t test. The scan omits ancestry and technical covariates. These marginal
associations cannot establish causality.

- `overview.arrow.gz` contains 664,346 markers. It retains all scores of
  at least 5, a seeded 3.5% sample and the strongest association in each
  nonempty bin at resolutions of 8,192 bp and coarser.
- `detail.tsv.gz` contains all 9,987,213 scores and annotations. The plot
  uses it at spans up to 2 Mb. Coordinates are zero-based, half-open hg19
  intervals. Allele changes use the hg19 reference base. Gene overlaps
  include introns.
- `all.tsv.gz` adds chromosome offsets, lengths and dosage strings. Each
  character in `calls` is one donor's A1 count in consistent sample order.
  These are individual-level genotypes. Seven smaller tables named by bin
  width in bp retain one peak per nonempty bin. Each BGZF table has a
  companion Tabix index.
- `genes.tsv.gz` has one row per autosomal locus (28,379 rows). The `exons`
  column alternates gap and exon lengths from the start of the locus.
  When labels overlap, the plot gives longer genes priority.

See [rights and attribution](RIGHTS.md) before reusing the files.
