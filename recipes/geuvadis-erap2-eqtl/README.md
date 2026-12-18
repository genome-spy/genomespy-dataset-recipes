# ERAP2 expression and linkage disequilibrium

Why do so many variants near ERAP2 show similar associations with its
expression? [Explore the peak on chromosome 5](specs/overview.json) and
compare it with the blocks of correlated variants below the Manhattan plot.
GEUVADIS and the 1000 Genomes Project share donors, so the association scan
and the linkage disequilibrium (LD) calculation can use the same 344 people.

## Prepare

Run from the repository root with uv, curl, a C compiler for py2bit and
about 6 GB of free space. For a local preview using current NCBI literature
counts, run the following command.

```sh
uv run --locked --script recipes/geuvadis-erap2-eqtl/scripts/prepare.py --current-labels
```

This mode caches the first download of the changing NCBI Gene to PubMed
mapping as `download/current-gene2pubmed.gz`. Only the priorities of
overlapping gene labels may differ. The script checks the remaining gene
fields and all 19 other files against [provenance.json](provenance.json).
Keep this preview local.

For an exact v1 build, use one of these options.

- Run the same command without a flag with the pinned inputs in `download/`.
  The script fetches missing files and rejects changed checksums. The
  original `gene2pubmed.gz` snapshot is from 14 December 2026 and the
  upstream URL changes regularly.
- Replace `--current-labels` with `--published-genes` to reuse the verified
  v1 gene track and rebuild the other files from the expression matrix,
  genotype panel and hg19 sequence. For the first upload, put the supplied
  v1 `genes.json.gz` in `download/`. Subsequent builds can fetch it from
  the release URL automatically.

Both release modes check the byte size and SHA-256 of every output and
query the ERAP2 region in every indexed table. Use `--verify-only` to
repeat these checks on existing files without fetching inputs.

## Explore

Serve just `specs/` and `output/` as sibling directories over HTTP with
byte range support. Load `specs/overview.json` in GenomeSpy Core with the
Arrow reader and Tabix source enabled.

- Move the −log₁₀(p) cutoff to highlight associations in light blue.
  The cutoff leaves the variants used for LD unchanged.
- Zoom out to compare ERAP2 with the rest of the autosomes. The overview
  loads independently of the LD matrix. Zoom in to see individual variants
  and gene models.
- Hover over a matrix cell to see the two variants and their r². GenomeSpy
  selects representative variants by genomic position and association
  strength and computes squared Pearson correlations of their dosage
  vectors in the browser, separately for each chromosome. At spans of
  10 kb or less the input includes all tested variants in the window.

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
- `genes.json.gz` contains 28,379 autosomal loci with merged RefSeq exons.
  Counts of distinct linked PubMed records determine label priority.

See [rights and attribution](RIGHTS.md) before reusing the files.
