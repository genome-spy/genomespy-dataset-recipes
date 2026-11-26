# GM12878 DpnII contact map

Prepare a cis-only Juicer `.hic` file for a zoomable GenomeSpy contact map.

## Why this dataset

Rao et al. used in situ Hi-C to study chromatin folding in GM12878
lymphoblastoid cells. Their paper describes a contact between the **SELL**
promoter and a distal enhancer at hg19 chr1:169.57–169.68 Mb. The contact is
visible at 5 kb in the DpnII matrix and gives the triangle example a locus with
a published interpretation. [Study and figure](https://pmc.ncbi.nlm.nih.gov/articles/PMC5635824/#F5) · [GEO GSE63525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525)

The derivative keeps intrachromosomal matrices for all 25 source chromosomes
and the nine base-pair resolutions from 5 kb to 2.5 Mb. Like the JBrowse demo,
it omits interchromosomal matrices, fragment-delimited resolutions, and
embedded QC statistics and plots. The whole-genome overview is rebuilt from
the retained contacts.

## Run

Requires `uv`, `curl`, and Java 11 or newer. The source download is 4.70 GB.
Keep space for the compressed contact table, temporary Juicer files, and the
output. Juicer runs with a 4 GiB Java heap.

```bash
uv run --script recipes/geo-gm12878-dpnii-hic/scripts/prepare.py
```

Use `--java /path/to/bin/java` to select a Java installation. The script
downloads and verifies the pinned input and Juicer Tools release, reads raw
5 kb cis counts, and rebuilds the coarser levels. It recalculates
`VC`, `VC_SQRT`, and `KR` on the rebuilt matrix.

The script verifies the GEO input and rebuilt file against the SHA-256 hashes
in `provenance.json`. The recorded build used OpenJDK 26.0.2.1 on macOS arm64.

## Outputs

- `output/gm12878-dpnii-cis.hic` contains observed counts on hg19. Coordinates
  use zero-based base-pair bins with half-open intervals.
- `work/verification.json` records the source and output hashes and the
  validation results from a completed run.
- [SELL triangle preview](specs/sell-triangle.json) uses the local output.
  Open it in a GenomeSpy build with the `hic` source.

## Validation and limitations

Preparation checks the chromosome sizes and matrix index, compares raw
pixels at the SELL locus at 5, 10, and 25 kb, and checks normalization vectors
for chr1 at 5 and 10 kb. Balancing can be unavailable for sparse chromosomes
at a particular resolution.

## Data rights

See [RIGHTS.md](RIGHTS.md) for the hosting decision and attribution requirements.
