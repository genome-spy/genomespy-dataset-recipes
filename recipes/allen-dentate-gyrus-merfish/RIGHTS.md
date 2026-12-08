# Data-rights review

## Scope

The inputs are the Allen Brain Cell Atlas per-section log2 expression matrices for all 59 released coronal MERFISH sections of `C57BL6J-638850` and the `20241115` MERFISH cell metadata with cluster annotation, the `20231215` MERFISH CCF assignments by cell label, and the `20230630` Allen CCF region-name table. The outputs are four reduced cell tables with derived UMAP coordinates and a tissue-coordinate extract from the same section.

## Evidence and interpretation

The Allen Institute licenses the MERFISH expression matrices and associated metadata under CC BY-NC 4.0. The matrices are the per-section releases of that assay. The license permits sharing and adaptation for noncommercial purposes with attribution. The CCF assignments carry the same license, and the Allen Institute’s general terms permit noncommercial research use, adaptations, and distribution of the CCF naming data with attribution. [Allen CCF assignments](https://alleninstitute.github.io/abc_atlas_access/descriptions/MERFISH-C57BL6J-638850-CCF.html), [Allen CCF hierarchy](https://alleninstitute.github.io/abc_atlas_access/descriptions/Allen-CCF-2020.html), [Allen Terms of Use](https://alleninstitute.org/legal/terms-of-use), [Allen dataset terms](https://alleninstitute.github.io/abc_atlas_access/descriptions/MERFISH-C57BL6J-638850.html), [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/)

## Conditions

Credit the Allen Institute and Allen Brain Cell Atlas, cite Yao et al., credit the Allen Mouse Common Coordinate Framework, link the upstream sources and applicable terms, and identify the outputs as reduced and transformed. Any hosting and reuse under this license must be noncommercial. The recipe repository’s CC0 dedication applies to the authored recipe, independent of the dataset license. [Publication](https://www.nature.com/articles/s41586-023-06812-z), [Pinned sources](provenance.json)

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

Reviewed: 2026-12-05
