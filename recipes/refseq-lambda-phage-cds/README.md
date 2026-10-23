# Lambda phage RefSeq coding sequences

Extract coding-sequence annotations from a pinned GenBank record into a small,
sorted JSON table for GenomeSpy.

## Why this dataset

The motivation is to replicate a
[gbdraw](https://github.com/satoshikawato/gbdraw) lambda phage plot using
GenomeSpy's declarative visualization grammar. The accompanying spec expresses
strand-directed arrows, underlined product labels, and connecting leaders using
an index scale, layered marks, measured text widths, and pileup for label
placement during zooming and resizing.

Lambda phage's compact reference genome, **NC_001416.1**, has genes on both
strands, overlapping CDS intervals, and densely clustered product labels. It
makes a useful example of annotation conversion and interactive label layout
without requiring a large genome or indexed binary files.

The reference gbdraw plot provided the visual target. The matching annotated
record was found in gbdraw's tutorial fixtures. The input
remains pinned to that exact snapshot rather than fetching a changing current
annotation for the same sequence version. NCBI RefSeq is the biological source;
gbdraw provides the immutable copy, not the wrangling code or visualization.
Exact source identity and accepted fingerprints are in
[`provenance.json`](provenance.json).

## Run

Requires [uv](https://docs.astral.sh/uv/) and Python 3.12 or newer. There are no
third-party Python dependencies or script lockfile.

From the recipes repository root:

```sh
uv run --script recipes/refseq-lambda-phage-cds/scripts/prepare.py
uv run --script recipes/refseq-lambda-phage-cds/scripts/prepare.py --verify-only
```

Preparation downloads the pinned input to `download/`, validates its identity,
extracts every CDS, converts coordinates, normalizes wrapped qualifier
whitespace, and writes `output/lambda-cds.json`. Subsequent runs reuse the
verified cache. `--verify-only` checks the existing output's fingerprint and
biological contract without downloading or rewriting files. To use an existing
copy of the exact input, add `--source <path-to-NC_001416.gb>` to preparation.

Load the standalone [specification](specs/gene-map.json) in GenomeSpy after
preparation. It reads `../output/lambda-cds.json` and initially displays
5,000–32,000 bp, with zooming and panning across the full reference genome.

## Outputs

`output/lambda-cds.json` contains one object per CDS, sorted by `start`, `end`,
and `locusTag`:

| Field          | Meaning                                                       |
| -------------- | ------------------------------------------------------------- |
| `chrom`        | Reference accession, `NC_001416.1`                            |
| `start`, `end` | Zero-based inclusive start and exclusive end                  |
| `strand`       | `+` or `-`; reverse-strand intervals still have `start < end` |
| `gene`         | Source gene symbol, or an empty string when absent            |
| `product`      | Source product name with wrapped whitespace normalized        |
| `locusTag`     | Unique source CDS locus tag                                   |
| `proteinId`    | Source RefSeq protein accession                               |

Sequence, translations, and non-CDS features are omitted. No genes are merged,
deduplicated, reannotated, or assigned to precomputed label rows. Presentation
and viewport-dependent layout remain in the spec.

## Validation and limitations

Preparation and verification check fingerprints, required fields and types,
coordinate bounds, ordering, unique locus tags, strand counts, missing gene
symbols, and the representative G/T and T/H overlaps. Exact results are in
`provenance.json`. The JSON contract adds `chrom` to the earlier local prototype
while preserving its other annotation fields and records.

The input is a provisional RefSeq annotation snapshot. The parser deliberately
supports this record's contiguous and complemented CDS locations; compound or
partial locations are rejected. This is not a general GenBank converter or a
current reannotation of lambda phage.

The prototype keeps genuine gene overlaps, uses a fixed height, and omits labels
whose gene midpoint is outside the viewport. It is intended for desktop-width
exploration; especially narrow screens can require more room for label rows.

## Data rights

See [`RIGHTS.md`](RIGHTS.md): the reduced annotation extract is eligible for
GenomeSpy-managed hosting with attribution and the NCBI policy notice. The
proposed release root is
`https://data.genomespy.app/datasets/refseq-lambda-phage-cds/v1/`.
