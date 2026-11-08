# Mouse fetal chromatin on chromosome 1 (mm10)

This recipe prepares 256 ENCODE histone ChIP-seq signal tracks across the
complete 195,471,971-base mm10 chromosome 1. It combines four tissues, four
developmental stages, eight histone marks and two biological replicates per
condition. Native BigWig intervals and values are retained during extraction and
combined into one Figwig with typed track metadata and regional summary indices.
Companion mm10 reference tracks provide ENCODE4 cCREs, cytobands and GENCODE M25
genes.

The accepted Figwig is **5.25 GB (4.89 GiB)**. Its exact size and SHA-256
fingerprint are recorded in `provenance.json`. The matching chromosome-only
BigWigs are reproducible intermediates, not publication artifacts.

## Why this dataset

The panel comes from the mouse fetal chromatin atlas of
[Gorkin et al. (2020)](https://doi.org/10.1038/s41586-020-2093-3). It extends the
biological setting of the smaller
[`encode-mouse-fetal-development-mm10`](../encode-mouse-fetal-development-mm10/)
recipe while using one complete chromosome for sustained panning and zooming.
The selection is balanced rather than based on the strongest signals:

| Dimension            | Retained values                                                         |
| -------------------- | ----------------------------------------------------------------------- |
| Tissue               | Forebrain, heart, limb, liver                                           |
| Embryonic stage      | E11.5, E12.5, E13.5, E15.5                                              |
| Histone mark         | H3K27ac, H3K27me3, H3K36me3, H3K4me1, H3K4me2, H3K4me3, H3K9ac, H3K9me3 |
| Biological replicate | 1, 2                                                                    |

Both narrow peaks and broad domains are represented. Selecting all 256 tracks,
one mark's 32 tracks, or one tissue and mark's eight tracks exercises different
access patterns. The retained chromosome is much larger than a normal viewport,
so detailed navigation can read new data even after the initial view is cached.
Compressed file size depends on the native signals and writer; a large raw
payload does not imply equally large overview summaries.

The source tissues are embryo pools. The 256 rows represent 16 tissue-stage
conditions, each assayed for eight marks with two biological replicates per
mark. Replicate numbers alone do not establish sample pairing between marks.
E10.5 is excluded because the atlas used a modified ChIP protocol at that stage.

## Run

Python 3.12 or newer and `uv` are required. Run from the recipe repository root:

```bash
uv run --locked --script \
  recipes/encode-mouse-fetal-chromatin-mm10/scripts/prepare.py
```

The preparation and verification scripts pin the upstream
[`jmschrei/figwig` main commit `e900897b`](https://github.com/jmschrei/figwig/commit/e900897b1965a6dd734172fa48ff82f711a795e1)
in their dependency declarations and uv locks. A normal build always enables
regional summary indices. To rebuild just the Figwig with this writer while
reusing verified BigWig extracts:

```bash
uv run --locked --script \
  recipes/encode-mouse-fetal-chromatin-mm10/scripts/prepare.py --rebuild-figwig
```

Preparation uses the accepted source manifest in `provenance.json`, extracts chr1
through remote byte-range reads, and writes `output/chromatin.fw`.
It does not download the complete genome-wide BigWigs. Inputs, intermediates and
outputs remain in ignored `download/`, `work/` and `output/` directories. New
BigWig extracts, extraction reports, conversion state and validation reports go
under `work/full/`. The 256 extracts total about 14.69 GB; allow at least 25 GB of
free disk space for a new build.

Preparation also downloads three pinned reference files. The gene models reuse
the accepted annotation from the
[`mcca-cell-line-atlas-mm10`](../mcca-cell-line-atlas-mm10/) recipe, including
its NCBI PubMed citation scores. Preparation uses Zopfli to gzip the TSV when
available and Python's gzip encoder otherwise. To prepare just the references
without reading or rebuilding the signal panel:

```bash
uv run --locked --script \
  recipes/encode-mouse-fetal-chromatin-mm10/scripts/prepare.py --annotations-only
```

Add `--verify-only` to check the references offline. The gene annotation must
decompress to the exact pinned TSV. Zopfli 1.0.3 with 15 iterations reproduces
the gzip bytes pinned for publication. To regenerate those bytes after using
the fallback, move the local gzip file aside and rerun preparation with Zopfli.

Existing `output/bigwigs/` extracts and their `output/extraction/` reports are
reused in place after fingerprint checks. They are retained for local testing,
along with the old comparison tables, but are excluded from accepted outputs
and the upload manifest. A new build does not generate those tables.

The same preparation command regenerates missing BigWig intermediates from the
pinned remote sources, even when the Figwig already exists. Completed extracts
are reused, so only missing tracks need remote extraction. After validation,
BigWig caches may be removed if they are no longer needed for testing; numerical
verification requires regenerating them first. Keep each retained extract with
its extraction report. No cleanup is performed automatically.

A smaller conversion checks sizing and the source workflow before a full run:

```bash
uv run --locked --script \
  recipes/encode-mouse-fetal-chromatin-mm10/scripts/prepare.py --pilot
```

The pilot contains all four tissues at E12.5, both replicates and eight marks
(64 tracks) over `chr1:161,000,000-166,000,000`. Its artifacts stay in `work/pilot/`
and do not replace the accepted full-chromosome outputs. The optional `--workers`
argument controls extraction concurrency (1–16 processes); the default is four.
Conversion and numerical verification use at most the available CPU count.
Completed BigWig extracts are checksummed and reused when a run is restarted.

Verify the completed local dataset without downloading sources again:

```bash
uv run --locked --script \
  recipes/encode-mouse-fetal-chromatin-mm10/scripts/prepare.py --verify-only
```

The source-selection script is a maintenance entrypoint for resolving an explicit
new input manifest. Ordinary preparation uses the pinned manifest and does not
silently search for newer files.

## Output

- `output/chromatin.fw`: one position-order Figwig with 256 float32 tracks,
  eight tracks per group, 16,384-base tiles, four zoom levels and NaNs for
  missing observations. Typed track attributes include unique IDs, readable
  labels, tissue, numeric embryonic age, stage, mark, replicate, ENCODE
  provenance and audit-code counts. No separate sample table or signal index is
  required. Embedded version-2 summary indices use profile 2 with 32 KiB decoded
  windows for regional summary access. The indices preserve the stored summary
  values.
- `output/external-data/encodeCcreRegistry.mm10.bb`: the unchanged
  UCSC-distributed ENCODE4 mm10 registry, with 926,843 cCREs in eight classes.
  The indexed BigBed retains the registry's coordinates, identifiers, colors and
  maximum Z-scores.
- `output/external-data/gencodeGenes-mm10.tsv.gz`: 55,274 GENCODE M25 gene models
  on canonical chromosomes, with merged isoform exons and NCBI PubMed citation
  scores. The gzip payload matches the MCCA recipe's accepted v1 annotation.
- `output/external-data/cytobands.tsv.gz`: the unchanged UCSC mm10
  `cytoBandIdeo` table, containing 621 records before the view's canonical
  chromosome filter.

Coordinates are zero-based, half-open and retain the original mm10 positions.
Gaps inside chr1 remain missing, distinct from measured zeros. Histone signals
cover only chr1; the reference tracks cover the canonical mm10 genome. An empty
signal view on another chromosome is not evidence of inactivity. The exact input
identities, output fingerprints and validation results are in
[`provenance.json`](provenance.json).

## Local specs

- [`specs/spec-figwig.json`](specs/spec-figwig.json) is the default Figwig view.
  Fast mode uses rounded sum summaries at coarse scales, with missing bases
  contributing zero to those means. Below tile resolution, it reads raw values
  and averages observed bases.
- [`specs/spec-figwig-exact.json`](specs/spec-figwig-exact.json) uses
  observed-base means at every scale. Broad views can transfer and decode a
  large fraction of the file; the full-chromosome bookmark is deliberately
  expensive in this mode.
- Both Figwig roots use `../output/chromatin.fw` for signals and the three
  companion reference files. They require a local GenomeSpy build with the
  Figwig data source and metadata backend.
- [`specs/spec-bigwig.json`](specs/spec-bigwig.json) and
  [`specs/index.html`](specs/index.html) remain for testing the legacy BigWigs,
  sample table and regions already under `output/`. These comparison files are
  not part of the Figwig release or regenerated by preparation.

All root specs share the mm10 cytoband, cCRE and gene tracks. Cytoband names
such as `1qA1` and GENCODE gene symbols are searchable. The cCRE track shows
individual elements below a one-megabase genomic span and a zoom prompt at
broader scales. Colors follow the eight ENCODE4 registry classes. These are
integrated annotations across biosamples; a cCRE's class does not establish its
activity in a particular fetal tissue or stage, or a target gene.

Use the same local App build when comparing formats.

With a local GenomeSpy App running at port 8080, open:

```text
http://localhost:8080/?spec=private/genomespy-dataset-recipes/recipes/encode-mouse-fetal-chromatin-mm10/specs/spec-figwig.json
```

The initial view is a ten-megabase landscape around Prrx1. Shared bookmarks
change genomic scale, jump to Pax3 or Myog, and select 256, 32 or eight tracks.
These bookmarks do not assert a particular regulatory effect. Sample identities
and attributes come from file metadata, while the signal source follows
`visibleSamples`.

Rows share a dynamic linear y-scale. Filter to a single histone mark before
comparing biological magnitudes; grouping alone does not create separate scales
for each mark. The native fold-change values are not calibrated absolute
histone-modification abundance. The compact audit counts expose source warnings
and not-compliant categories; the pinned source manifest retains the codes.

## Optional local writer comparison

The official `output/chromatin.fw` already includes summary indices. The earlier
fork-built `output/chromatin-indexed.fw` and its comparison specs are retained
locally for testing and excluded from publication. Its original unindexed v2
source is archived at `work/releases/v2/chromatin.fw`.

The optional helper now pins the same upstream writer as preparation. To create
a fresh local sibling from the current accepted `output/chromatin.fw` when no
`output/chromatin-indexed.fw` exists:

```bash
uv run --locked --script \
  recipes/encode-mouse-fetal-chromatin-mm10/scripts/index_summaries.py
```

This entrypoint uses `add_file()` to
copy compressed raw chunks and regenerate the same summary pyramid with profile-2
indices and 32 KiB decoded windows. The original file is read-only, and an
existing indexed sibling is never overwritten. Add `--verify-only` to repeat the
metadata, statistics, complete summary-pyramid and sampled raw-value comparisons.
Fingerprints and validation are written to ignored
`work/summary-index-comparison.json`. This local comparison does not change the
accepted release or publication inventory.

Open `specs/spec-figwig-indexed.json` through the same local App as
`specs/spec-figwig.json`. Both use the same bookmarks, row layout and display
settings; only the indexed spec and its imported metadata/signal specs use the
sibling file. Use a GenomeSpy reader supporting the regional summary index.

## Validation and limitations

Reference preparation verifies SHA-256 fingerprints and checks the gene
annotation after decompression. Provenance records the accepted reference counts.
The gene and cytoband tracks use the same data and presentation as the MCCA
recipe. No gene-model transformation is repeated in this recipe.

Signal preparation compares every extracted native interval with its source and
checks the balanced panel, source identities, chromosome length, coordinate
order and typed metadata. Numerical checks cover raw values, observed-base
means, selected raw tile sums and the complete stored summary pyramid. Offline
verification checks accepted artifact hashes and repeats the numerical queries.
It also requires a valid version-2 summary index and compares indexed regional
summary reads with complete summary arrays at every level. ENCODE audit counts
describe distinct experiment-level categories, not independent file QC results.
Source audits and processing caveats remain attached to the input manifest.
Range extraction records the provider's whole-file MD5 but does not recompute
it, because the complete upstream files are not downloaded.

This is a browser exploration dataset, not a differential histone analysis or an
independent performance comparison. Cold and cached access behave differently.
Figwig fast summaries and BigWig zooms can have different bins and aggregation
semantics, so their display timings alone do not establish equal numerical
results. Exact comparisons require the same missing-value policy and intervals.
No RNA expression measurements are added to this panel.

## Data rights

The [rights record](RIGHTS.md) permits hosting this ENCODE derivative with
attribution. Preparation is local-only. The publication inventory includes the
Figwig and all three reference files, with generated provenance and attribution
sidecars. BigWig intermediates and legacy sample/region tables remain excluded.
The proposed release root is
`https://data.genomespy.app/datasets/encode-mouse-fetal-chromatin-mm10/v5/`.
