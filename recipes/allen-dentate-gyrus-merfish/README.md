# Allen MERFISH mouse brain cell tables

This recipe prepares cell tables from the Allen Brain Cell Atlas for one adult
mouse, `C57BL6J-638850`. Each matched cell has a measured tissue position, an
expression-derived UMAP position, and atlas annotations.
[Allen MERFISH dataset](https://alleninstitute.github.io/abc_atlas_access/descriptions/MERFISH-C57BL6J-638850.html)
· [Yao et al. (2023)](https://doi.org/10.1038/s41586-023-06812-z)

## Why this dataset

The atlas links gene expression to tissue position at single-cell resolution
across one brain. Section 38 gives GenomeSpy a compact example with both
immature and mature dentate gyrus subclasses. The full-brain table lets examples
compare where similar cells occur across all 59 released coronal sections.

Allen distributes expression matrices, spatial and cell-type metadata, and
Common Coordinate Framework (CCF) assignments as separate files. The recipe
joins these sources by cell label and maps CCF parcels to broad anatomical
regions. The resulting Arrow tables contain the columns GenomeSpy needs to load
the linked views directly.
[Allen MERFISH tutorial](https://alleninstitute.github.io/abc_atlas_access/notebooks/merfish_tutorial_part_1.html)
·
[CCF assignments](https://alleninstitute.github.io/abc_atlas_access/descriptions/MERFISH-C57BL6J-638850-CCF.html)

The pinned MERFISH matrices contain expression values and have empty per-cell
embedding groups. Allen's published whole-brain and neighborhood UMAPs use 10x
RNA-seq cells. This recipe fits UMAP from the 500 measured MERFISH genes so
every plotted expression position corresponds to a cell with a measured tissue
position. Each yearbook uses one model across sections, which makes the
positions comparable within that yearbook.
[Allen cluster neighborhoods and embeddings](https://alleninstitute.github.io/abc_atlas_access/notebooks/cluster_groups_and_embeddings_tutorial.html)

## Run

Run from the dataset-recipes repository root with `uv` and Python 3.12.

```bash
# Section 38 and the two dentate gyrus files
uv run --locked --script recipes/allen-dentate-gyrus-merfish/scripts/prepare.py

# Nine-section yearbook
uv run --locked --script recipes/allen-dentate-gyrus-merfish/scripts/prepare.py --yearbook

# All 59 sections
uv run --locked --script recipes/allen-dentate-gyrus-merfish/scripts/prepare.py --full-yearbook
```

A cold build downloads about 1.54 GB for section 38 or about 9 GB for the
full-brain table. Later runs verify and reuse the pinned inputs in `download/`.

Once all five outputs are present, verify their sizes, SHA-256 hashes, and row
counts locally.

```bash
uv run --locked --script recipes/allen-dentate-gyrus-merfish/scripts/prepare.py --verify
```

## Outputs

All files are gzip-compressed Arrow IPC streams written to `output/`.

| File                                   |      Rows | Coverage                                                        |
| -------------------------------------- | --------: | --------------------------------------------------------------- |
| `whole-section-cells.arrow.gz`         |   120,065 | All expression-matched cells in section 38                      |
| `full-section-yearbook-cells.arrow.gz` | 3,936,337 | All expression-matched cells across the 59 released sections    |
| `section-yearbook-cells.arrow.gz`      |   850,500 | Expression-matched cells across nine sections around section 38 |
| `dentate-gyrus-cells.arrow.gz`         |       876 | Two granule-lineage subclasses in a crop of section 38          |
| `surrounding-tissue.arrow.gz`          |     6,613 | Tissue coordinates for the other cells in that crop             |

The whole-section and yearbook tables share these fields:

- `cellId` is the Allen cell label used to join records.
- `spatialX` and `spatialY` are section-local tissue coordinates in millimeters.
  `umapX` and `umapY` are coordinates in the expression embedding.
- `atlasClass`, `subclass`, `supertype`, and `cluster` retain the Allen
  taxonomy. `mappingScore` is Allen's average correlation score for the mapping.
- `cellGroup` groups atlas classes into broader categories. `region` maps CCF
  assignments to broad divisions and preserves categories such as fiber tracts,
  ventricles, and unassigned cells.

These tables store coordinates and mapping scores as `float32` and
dictionary-encode categorical fields. The yearbooks add the Allen section number
`section` and the zero-based `sectionIndex`, both stored as `uint8`. Rows are
ordered by section and then by cell ID. The full-brain file also includes
`drawRank`, a one-based `uint32` rank in a reproducible shuffle of all matched
cells.

## Validation and limitations

Preparation checks cell-label uniqueness, finite expression and embedding
values, and Arrow round trips. Before fitting a shared yearbook model, the
script verifies that each section has the same 500 unique measured gene IDs in
the same order. Matching by cell label excludes 121 annotation-only and 9,894
expression-only rows from section 38. The yearbooks retain matched cells without
a CCF match under `No CCF assignment`.

Each embedding uses 30 principal components of Allen's log2 expression values
with blank probes excluded. The standalone section 38 embedding fits all matched
cells. The nine-section yearbook fits on 4,000 cells per section and the
full-brain yearbook uses 600 per section. The remaining matched cells are
projected into the corresponding yearbook's embedding. The models are fitted
independently, so each output has its own UMAP coordinate space.

The dentate gyrus extract fits its own embedding and derives `maturation` from
the atlas subclasses `038 DG-PIR Ex IMN` and `037 DG Glut`, labeled `Immature`
and `Mature` respectively. The exact crop, model settings, output checksums, and
accepted validation results are recorded in provenance.
[Provenance](provenance.json)

## Data rights

These reduced and transformed Allen datasets are eligible for noncommercial
GenomeSpy hosting under CC BY-NC 4.0 with the attribution and source notices
documented in the rights record. [Rights review](RIGHTS.md) ·
[Proposed v9 release root](https://data.genomespy.app/datasets/allen-dentate-gyrus-merfish/v9/)

## Local example specs

The specs load the generated files from `output/`.

- [Section 38 docs layout](specs/whole-section-docs.json) and
  [alternate layout](specs/whole-section.json)
- [Full-brain yearbook](specs/full-section-yearbook.json) and
  [nine-section yearbook](specs/section-yearbook.json)
- [Dentate gyrus close-up](specs/overview.json)
