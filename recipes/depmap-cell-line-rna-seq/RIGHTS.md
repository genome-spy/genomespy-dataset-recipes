# Data-rights review

## Scope

This review covers `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `Model.csv`,
and the explanatory `README.txt` from **DepMap 24Q4 Public, version 1**,
authored by **Broad DepMap** and posted December 10, 2024. The files are pinned
by Figshare file IDs, sizes, provider MD5, and SHA-256 in `provenance.json`.

Derived outputs are a 60-model/72-gene standardized expression extract,
cell-line and gene metadata extracts, two computed clustering trees, and a
layout summary. `NOTICE.txt` accompanies the extract. The original large
matrix, full metadata table, and provider README are not redistributed.
No CellMiner data or donor demographic fields are included.

## Evidence and interpretation

- The [exact archived release](https://plus.figshare.com/articles/dataset/DepMap_24Q4_Public/27993248/1)
  lists **CC BY 4.0**, identifies Broad DepMap as author, and records the
  contributor's confirmation that the files and description may be publicly
  distributed under the selected license.
- The [version-specific Figshare API record](https://api.figshare.com/v2/articles/27993248/versions/1)
  confirms that license and enumerates the exact input files. Release DOI:
  [10.25452/figshare.plus.27993248.v1](https://doi.org/10.25452/figshare.plus.27993248.v1).
- [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) permits sharing and
  adaptation, including commercial use, subject to attribution and its other
  conditions. The [legal text](https://creativecommons.org/licenses/by/4.0/legalcode.en)
  governs retention of supplied notices and identification of modifications.

The archived release's grant covers these expression and model-metadata files
and their transformed subset. This assessment does not infer a license for
other DepMap releases, portal-only downloads, or separately licensed datasets.
It is based on the explicit release license, not on previous redistribution
or fair-use reasoning.

## Conditions

- Credit **Broad DepMap (2024), DepMap 24Q4 Public**, link the exact release DOI
  and **CC BY 4.0**, retain supplied notices where applicable, and identify the
  selection, standardization, clustering, and metadata extraction.
- Retain the generated `NOTICE.txt` with redistributed artifacts. Any future
  hosted release also needs its README/provenance sidecars linking the exact
  recipe commit, as described in the repository publishing guide.
- Do not imply Broad Institute/DepMap endorsement or apply additional legal
  or technological restrictions that prevent uses allowed by CC BY 4.0.
- Do not label the input or derived data CC0. The repository dedication covers
  original scripts, specifications, prose, and authored metadata only.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

The versioned proposed URL and exact artifact allowlist are recorded in
`provenance.json`. This request covers local preparation and prototyping;
no upload or public consumer change is performed.

Reviewed: 2026-10-15
