# Genome-wide studies for GWAS Viewer

Build all eight studies or choose one. Rice diversity and Arabidopsis have
separate salt and rainfall builds. Each study opens in the shared GenomeSpy
viewer with a Manhattan plot, gene annotations and an LD heatmap. Brush the
same variants to compare SuSiE-RSS with Wakefield ABF. SuSiE-RSS uses signed
LD. Wakefield ABF uses the effect estimate (β) and standard error (SE).

The plant and fly panels show how LD varies across species. MAGE and
GEUVADIS let you compare expression traits and explore dense human genotypes.
Pan-UKB pairs published statistics with an external LD panel.

| Study | Traits | Source of β and SE |
| --- | ---: | --- |
| Rice, fly, Arabidopsis, MAGE | 11, 6, 11, 7 | Refit each measured trait with the listed covariates. Store every retained marker in `*.linear.bin`. |
| Temperate rice, bread wheat | 7, 6 | Fit measured rice traits and pooled wheat trait estimates with five genetic principal components. |
| Rice salt response | 6 | Fit root and shoot dry mass and salt-to-control ratios from published adjusted means. |
| Arabidopsis rainfall | 4 | Refit relative fitness using the original field measurements. |
| GEUVADIS | 1 | Refit ERAP2 with an intercept. Store every retained SNP in `effects.tsv.bgz`. |
| Pan-UKB | 1 | Use published `beta_EUR` and `se_EUR`. The viewer fetches the brushed region or reads the optional cache. |

## Rebuild

Install uv and curl. Allow about 23 GB of free disk space for the full build
including roughly 8 GB of downloads. The scripts use Python 3.12.
Run from the recipes repository root.

```sh
recipe=recipes/gwas-fine-mapping
uv run --locked --script "$recipe/scripts/prepare.py"
```

Append a study ID from the table below to rebuild just that folder. Each run checks
the source hashes, stages results under `work/` and replaces the selected
study in `output/`. Keep the downloaded inputs in `download/`.

| ID | What to explore | Assembly | Counted allele |
| --- | --- | --- | --- |
| `rice-salt` | Root and shoot growth with and without salt in 365 varieties | IRGSP-1.0 | Array B (code 1) |
| `rice` | Grain length near GS3 and ten other traits | IRGSP-1.0 | BIM A1 |
| `temperate-rice` | Seed length and width in 107 accessions | IRGSP-1.0 | First observed base alphabetically |
| `wheat` | Grains per spike and yield in 280 lines | IWGSC RefSeq v1.0 | First base in the allele pair |
| `fly` | Female and male responses to cold, starvation and startle | BDGP6.46 | BIM A1 |
| `arabidopsis-rainfall` | Relative fitness in Madrid and Tübingen at two rainfall levels | TAIR10 | Binary code 1 |
| `arabidopsis` | Flowering, plant architecture and fitness in four rainfall treatments | TAIR10 | Binary code 1 |
| `mage` | Seven expression traits in 494 donors | GRCh37 | ALT |
| `geuvadis` | ERAP2 expression with dense local LD in 344 donors | GRCh37 | BIM A1 |
| `ukb-susie` | LDL cholesterol near APOE and across all autosomes | GRCh37 | ALT |

For the optional Pan-UKB cache, append `--zarr`. This builds and enables the
PCSK9, SORT1 and APOE windows in the same study. Outside those windows, and
everywhere in the default build, the viewer reads the original EUR summary
statistics and signed LD from Pan-UKB. Neither build downloads the entire LD
matrix.

### Check and open

```sh
uv run --locked --script "$recipe/scripts/prepare.py" --verify
mkdir -p ../gwas-viewer/data/examples
cp -R "$recipe/output/." ../gwas-viewer/data/examples/
```

Use the same study ID and `--zarr` option for preparation and verification.
The copy assumes a sibling viewer checkout with an empty examples directory.
The recipe builds independently of the viewer. To explore the results,
follow the viewer's installation instructions and start its development server.
The viewer owns the visualization spec.

Verification compares every file against the accepted build, including the
Tabix indexes and nested Zarr chunks. Numerical libraries, compression and
eigenvector signs can change bytes across platforms. Each build also checks
the scientific relationships below.

NCBI replaces its citation table and rice descriptions in place. If either
checksum changes, add `--current-labels` to **both** commands for a local
rebuild. Preparation reports the changed source hash. Verification then
ignores only the human gene scores and rice descriptions. It still checks
coordinates, genotypes, β, SE and every other study field. Keep the original
downloads to reproduce the exact labels in [provenance.json](provenance.json).

### Prepare the reviewed files for hosting

From the repository root, build and verify the five studies without
`--zarr` or `--current-labels`.

```sh
recipe=recipes/gwas-fine-mapping
for study in ukb-susie temperate-rice wheat rice-salt arabidopsis-rainfall; do
  uv run --locked --script "$recipe/scripts/prepare.py" "$study"
  uv run --locked --script "$recipe/scripts/prepare.py" "$study" --verify
done
```

Check the [per-study decisions](RIGHTS.md) before using the
[repository publisher](../../docs/publishing.md). Publish only the 47 files
listed in `distribution.artifacts`. Never upload the entire `output/` directory.
The two LDL modes share an output path,
but only the direct manifest matches the release checksum. The publisher
adds the rights notice and provenance. Serve the Data and model page and
its stylesheet with the viewer. Keep the credits accessible from the study.

Keep GEUVADIS and MAGE local pending privacy review. The full build and
`--verify` still cover both studies. Their individual genotypes can be linked
to public sample records even without donor labels. Keep the attribution and
privacy notices with each study. Do not try to identify donors.

## Study selection

- **Rice salt response** matches the [biomass workbook](https://doi.org/10.1371/journal.pgen.1006823.s025)
  to [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71553)
  by NSFTV number. Use the 365 lines with all six measures. Match GEO rows
  by marker ID to the [published HDRA map](https://doi.org/10.1038/ncomms10532).
  Exclude repeated positions, incomplete calls and minor allele frequencies
  below 5%. Count array B copies (AA = 0, AB = 1, BB = 2). The assay labels
  do not specify nucleotide identity. Fit each trait to five genetic PCs
  and genotype. The reported SE comes from this regression. These scans
  use the original biomass scale and ratios without further transformations.
- **Temperate rice** uses the [field traits](https://zenodo.org/records/50803).
  Match 107 accessions by exact ID and retain 9,896 complete common SNPs.
  Compare seed length on chromosome 7 with width on chromosome 5.
  Map RefSeq accession numbers to the 12 chromosomes using the GFF3 region rows.
- **Bread wheat** uses six [pooled estimates](https://zenodo.org/records/6908338)
  from Indian field trials. Match all 280 lines by ID. Keep 13,105 SNPs with
  at least 90% called genotypes across 21 chromosomes. Replace missing calls
  with the marker mean before PCA, regression and LD. Each SNP counts the
  two alleles called at that subgenome locus. All 14,790 input SNP IDs matched
  the chromosome and base in the [CerealsDB 35K v1 map](https://cerealsdb.grassroots.tools/CerealsDB/axiom_download.php).
  The paper used v2.1 to look up candidate genes. Use v1.0 coordinates for
  the supplied marker table.
- Both studies retain SNPs with minor allele frequency of at least 5%.
  Compute five PCs from all retained standardized markers. These marginal
  scans illustrate the viewer and differ from the original study models.
  Use the transcript with the largest total exon length for each gene.
- **Rice diversity panels** use the High Density Rice Array. Match RDP1 and RDP2 grain length
  by unique accession after removing the IRGC prefix. Join ten RDP1 traits by
  NSFTV ID. Omit missing measurements per trait and exclude samples with more
  than 7% missing calls. Compute five PCs on every tenth retained marker,
  starting at the first, across the matched union.
- **Fly** matches DGRP line means by ID and excludes lines with more than 10%
  missing calls. Use the first five published PCs, five inversion dosages and
  Wolbachia status. Treat chromosome arms separately and map code 23 to X.
  Both PLINK panels remove repeated positions and incomplete markers. Exclude
  fly indels. Require at least 5% minor allele frequency in every trait cohort.
- **Arabidopsis rainfall** uses the [field workbook](https://doi.org/10.6084/m9.figshare.6480599.v3).
  Match accessions in the D1 final set to D4 single-plant pots and the
  1001 Genomes calls. Divide lifetime fitness by its mean across the 507
  matched plants in each treatment. Fit each scan with five axes from the
  centered IBS matrix. Retain 1,843,827 common SNPs and pack only the matched
  plants. Use the January 2023 TAIR gene models and descriptions. The
  different sample and marker filters mean the results can differ from
  those of the full panel.
- **Arabidopsis full panel** averages repeated AraPheno measurements per accession.
  Match each cohort to the imputed 1001 Genomes calls. Use its five leading
  centered IBS axes and retain SNPs with at least 5% minor allele frequency
  in every cohort. The binary calls have no nucleotide labels.
- **MAGE** matches inverse-normalized TMM expression and covariates to the
  1000 Genomes Omni array. Exclude both columns in the v1 sample swap notice.
  Use sex, five genotype PCs and 60 PEER factors. Keep the first complete
  passing biallelic autosomal SNP per position with minor allele frequency
  at least 5%. Fetch only the ZIP range containing the two expression study files.
- **GEUVADIS** joins ERAP2 expression to European Phase 3 genotypes by donor
  ID. Regress ln(1 + RPKM) on each complete, polymorphic autosomal SNP with
  an intercept. Check REF against hg19 while retaining A1 as the counted allele.
- **Pan-UKB** uses the EUR results for phenotype 30780, both sexes, inverse-rank
  normalized. Keep high-confidence autosomal SNPs with finite statistics and
  positive SE. Join cache rows by position, REF and ALT. Check ALT frequency,
  Hail row order and signed correlations. Normalize the projected LD diagonal
  before writing the lower triangle. The reference panel covers a broader
  cohort than the trait scan.

## Files and checks

Coordinates are zero-based, with exclusive ends. Packed studies store
zero-based genome offsets in little-endian `positions.bin`. Use uint32 up
to 2³² bases and float64 for larger assemblies such as wheat.
Temperate rice and wheat provide `countedAlleles`, one effect base per SNP in marker
order. Only a cohort with `missing: "mean"` permits missing calls (code 3).
`calls.bgz` is gzip-compressed, marker-major, low bits first, with one bit
per Arabidopsis call and two elsewhere. `study.json` records sample indices,
orthonormal axes, units, prior SD and trait filenames. Each trait file has
four little-endian float64 vectors in marker order, t, −log₁₀(p), β and SE.

Remove the intercept and the same covariates from genotype and phenotype.
Fit the slope before normalizing the residuals. Use residual degrees of
freedom N − number of axes − 2. Compare β/SE with the signed partial
correlation t for every SNP and refit the strongest marker in each block
by full least squares. The initial prior SD is 0.15 times the matched
phenotype's sample SD, rounded to three significant digits, or 0.15 for LDL.

Indexed studies use `overview.arrow.bgz` for the Manhattan plot. GEUVADIS
adds the remaining points from `extra.tsv.bgz` at close zoom. For LD,
`markers.arrow.bgz` contains the strongest marker per 524,288 bp bin and
its 344 donor dosages. The six finer tables and `all.tsv.bgz` supply
regional LD. Each row gives the association score, chromosome parity, start
of the chromosome in genome coordinates and chromosome size. These tables
and `extra.tsv.bgz` have both TBI and CSI indexes. Brush fits use
`effects.tsv.bgz` with full calls, β and SE for every eligible SNP.

Pan-UKB uses `peaks.json` and optionally `coverage.json`, marker records
with β, SE and Z, and four Zarr v3 resolutions per window. Overview sampling
never determines the fit.

Gene tracks use Ensembl GFF3 for nonhuman studies and UCSC hg19 RefSeq
with NCBI Gene citation counts for humans. Overlap includes introns.
These exploratory reanalyses can miss variants and retain population
structure. See [RIGHTS.md](RIGHTS.md) before sharing any output.
