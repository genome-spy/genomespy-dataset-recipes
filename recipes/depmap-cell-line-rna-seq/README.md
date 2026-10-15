# DepMap RNA-seq clustered heatmap

This recipe prepares **60 cancer cell lines × 72 variable protein-coding genes**
from **DepMap 24Q4 Public**, with Ward dendrograms on both axes. Three narrow
annotation strips show cancer lineage, growth pattern, and primary/metastatic
sample origin. Cancer subtype and stable DepMap ModelID are available on hover.

## Why this dataset

Broad DepMap's archived [24Q4 Public release](https://doi.org/10.25452/figshare.plus.27993248.v1)
provides expression and matching model metadata under **CC BY 4.0**. It is a
reproducible, explicitly licensed alternative to the local CellMiner example.
Six models from each of ten cancer lineages keep a familiar 60 × 72 matrix
while providing diverse expression programs and compact metadata legends.
This balanced demonstration panel is not a representative cancer cohort.

The inputs are the release's `OmicsExpressionProteinCodingGenesTPMLogp1.csv`,
`Model.csv`, and `README.txt`. The expression file is already model-level,
with one `ACH-...` ModelID per row; no profile-to-model conversion is needed.
The release README identifies RSEM unstranded expression in **log2(TPM + 1)**.
Do not apply another logarithm. This recipe does not use the separately
released batch-corrected matrix. All accepted input identities are pinned in
[provenance.json](provenance.json), including provider MD5 and local SHA-256.

The visualization adapts the existing NCI-60 prototype's shared index scales,
orthogonal links, hierarchy gaps, hover, pan, zoom, and compact bottom legends.
All data and source annotations come from this DepMap release; CellMiner
metadata is not carried into the new recipe.

## Run

Install uv. From this repository's root:

```bash
uv run --locked --script recipes/depmap-cell-line-rna-seq/scripts/prepare.py
uv run --locked --script recipes/depmap-cell-line-rna-seq/scripts/prepare.py --verify-only
uv run --locked --script recipes/depmap-cell-line-rna-seq/scripts/prepare.py --test
```

The first command downloads missing inputs (about 507 MB for the expression
matrix), verifies their accepted identities, and regenerates all seven outputs.
The locked script uses Python 3.12, NumPy, and SciPy. `--verify-only` recomputes
and checks existing inputs/outputs without downloading or rewriting anything.
`--test` runs focused synthetic tests without requiring the dataset.

Preparation is deterministic:

1. Join expression rows to `Model.csv` by exact ModelID. Consider ten specified
   lineages in alphabetical order: Bowel, Breast, CNS/Brain, Kidney, Lung,
   Lymphoid, Myeloid, Ovary/Fallopian Tube, Pancreas, and Skin.
2. Within each lineage, consider ascending ModelID order. Require `ModelType`
   to be `Cell Line`, no annotated `EngineeredModel`, and nonblank cell-line
   name, PatientID, Oncotree code, primary disease, and subtype. Exclude
   `Non-Cancerous` and `Hereditary Spherocytosis`. Take the first six, skipping
   PatientIDs already chosen. Sort the final 60 ModelIDs for matrix output.
   PatientID identifies source tissue samples and is used only for this
   duplicate-sample safeguard; it is never output.
3. Exclude **all** expression columns sharing an Entrez ID. Require expression
   ≥ 1 in supplied log units (TPM ≥ 1) in at least six of the selected models,
   plus nonzero sample variance. Rank by descending variance of log expression,
   breaking ties by ascending Entrez ID; retain 72 genes before standardizing.
4. Subtract each selected gene's mean and divide by its sample standard
   deviation (`ddof=1`) across the 60 models.
5. Independently fit Ward linkage with Euclidean distances to the z-score
   matrix and its transpose. Apply optimal leaf ordering. Cut the sample tree
   into four display groups and the gene tree into six; these are presentation
   cuts, not validated cancer classes.
6. Extract only cell-line identifiers, cancer classifications, growth pattern,
   and sample origin. Display blank growth pattern/origin as `Unknown`.
   Include attribution and a modification notice with the derived artifacts.

For local preview, run `npm start` in the GenomeSpy checkout and open:

[Open the DepMap heatmap](http://127.0.0.1:8080/?spec=private/genomespy-dataset-recipes/recipes/depmap-cell-line-rna-seq/specs/heatmap.json)

Both trees share heatmap index scales. Annotation strips share row positions,
gaps, and navigation. Native bottom view titles use a shared
`metadata-column-title` style and reserve bottom `overhang`. All four legends
are collected below the labels; growth pattern and sample origin use compact
vertical keys. The gradient is 110 pixels long. Cell-line labels occupy
70 pixels, including their text offset. The description identifies the source,
license, and modifications. The color scale saturates at ±2.5 while stored
z scores and tooltips retain the full range.

## Outputs

All artifacts live in ignored `output/`; the authored
[specification](specs/heatmap.json) uses `../output/...` URLs.

| File | Contract |
| --- | --- |
| `expression-zscores.csv` | One row per selected ModelID in ascending order; `sample` plus 72 `gene<Entrez ID>` columns in variance-rank order. Z scores rounded to eight decimal places. |
| `cell-lines.csv` | `sample` (ModelID), zero-based clustered `row`, `cellLine`, `lineage`, `primaryDisease`, `subtype`, `oncotreeCode`, fitted `cluster`, `growthPattern`, and `sampleOrigin`; sorted by `row`. |
| `genes.csv` | `feature`, zero-based clustered `column`, source `symbol`, `entrezId`, fitted `cluster`, `varianceRank`, `meanLog2Tpm`, `sdLog2Tpm`, and `expressedCellLines`; sorted by `column`. Means/SDs refer to supplied log2(TPM + 1). |
| `cell-line-tree.json` | 119 nodes with `id`, `parent`, `height`, branch `cluster`, and descendant `leaves`; leaf IDs are selected ModelIDs. |
| `gene-tree.json` | 143 nodes with the same contract; leaves use `gene<Entrez ID>` keys. |
| `heatmap-layout.json` | Dimensions, hierarchy cuts, cluster sizes, and maximum merge heights. |
| `NOTICE.txt` | Broad DepMap attribution, exact release DOI, CC BY 4.0 link, and modification notice. Keep this with any redistributed extract. |

Trees use unrounded standardized values; merge heights are rounded to ten
places for serialization. Roots have `parent: null`; all other nodes identify
their parent. Zero-based indices are categorical display positions, not genomic
coordinates. No genome assembly or coordinate conversion is needed.
`work/run-manifest.json` and browser QA artifacts remain ignored.

## Validation and limitations

Preparation checks source sizes/SHA-256, the release's expression-unit
declaration, model/gene headers, unique model and symbol identifiers, exact
metadata joins, distinct selected PatientIDs, the balanced panel, finite
nonnegative selected expression, gene filtering and ranking, z-score moments,
valid linkage trees and contiguous cuts, output fingerprints, the publication
allowlist, and specification gap positions. Synthetic tests exercise ambiguous
IDs, selection order, duplicate-sample handling, source-value preservation,
invalid values, gene filtering, deterministic ties, and known Ward geometry.
The full matrix is scanned for row keys and widths, but numeric validation is
limited to the selected 60 rows. Verification reproduces accepted output bytes.

The source has 1,673 expression models and 19,193 gene columns; 34 columns
sharing 17 Entrez IDs are excluded rather than arbitrarily choosing aliases.
Source symbols and protein-coding classifications are retained. The stable-ID
panel selection is transparent but intentionally not random. Distinct
PatientIDs do not establish unrelated donors or resolve cell-line identity
controversies. Growth pattern and sample origin are historical annotations,
not measurements made with this RNA-seq run. Blank origin means `Unknown`,
not primary. Cancer lineage guides panel selection, but gene selection and
clustering do not use the labels. High variance favors strong differences
within this particular panel. These cell lines are not patient samples.
Tooltip log expression is reconstructed from rounded z scores and means/SDs.

The maintenance flag `--accept-initial-run` records the first manifest only
when `outputs` is empty. Ordinary runs never change provenance. Any future
change to accepted output bytes, panel, scientific meaning, or file contract
requires a new `releaseId`, reviewed fingerprints, and matching spec gaps.

## Data rights

[RIGHTS.md](RIGHTS.md) records eligibility for GenomeSpy-managed hosting under
CC BY 4.0 with attribution and a modification notice. The data retain their
upstream license; repository CC0 covers only original recipe material.
The proposed release root is
`https://data.genomespy.app/datasets/depmap-cell-line-rna-seq/v1/`.
Preparation and this prototype are local; this recipe does not upload data.
