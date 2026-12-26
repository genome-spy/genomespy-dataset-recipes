# GWAS Viewer redistribution review

Each decision applies only to the named outputs in the
[recipe inventory](provenance.json). An example can be built locally without
being eligible for public hosting.

| Example | Public hosting | Scope or remaining question |
| --- | --- | --- |
| Pan-UKB LDL | Eligible with conditions | Direct mode only. Serve the four files below. |
| Pan-UKB regional cache | Local only | Confirm reuse of the LD matrices and variant table. |
| Arabidopsis rainfall | Eligible with conditions | Four field treatments and TAIR gene models. |
| Arabidopsis full panel | Local only | The AraPheno and Ensembl inputs need separate review. |
| GEUVADIS ERAP2 | Eligible with conditions | Public Phase 3 dosages. See the donor safeguards below. |
| MAGE | Eligible with conditions | Public Omni calls and adjustment axes. See the donor safeguards below. |
| Temperate rice | Eligible with conditions | CC0 study and a RefSeq mapping extract. |
| Bread wheat | Eligible with conditions | CC0 study and IWGSC high-confidence gene models. |
| Rice diversity · salt response | Eligible with conditions | HDRA calls from GEO, CC BY biomass data and RefSeq coordinates. |
| Rice diversity · original 11 traits | Local only | Calls verified against GEO. Check mapping and reuse terms. |
| Fruit fly | Local only | DGRP redistribution remains unresolved. |

## Pan-UKB LDL

The [Pan-UKB terms](https://pan.ukbb.broadinstitute.org/downloads/index.html)
license GWAS results under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The [AWS listing](https://registry.opendata.aws/broad-pan-ukb/) identifies the
same source. The direct example uses published results for inverse-rank
normalized LDL cholesterol, phenotype 30780, both sexes, European cohort.
We filter high-confidence SNPs, sample the overview, convert positions and
add overlapping genes. We receive no individual UK Biobank genotypes.

The public data inventory consists of exactly these paths under `output/`:

- `ukb-susie/example.json` with `source` set to `direct`
- `ukb-susie/overview.arrow.bgz`
- `ukb-susie/peaks.json`
- `refseq-hg19.tsv.bgz`

Keep regional statistics, variant indexes and
[signed LD](https://pan.ukbb.broadinstitute.org/docs/ld/index.html) at Pan-UKB.
The GWAS license does not clearly cover republishing the LD products.
Confirm that scope with Pan-UKB before distributing any normalized Zarr
arrays, marker files or cache inventory.

### Conditions

- Credit Pan-UKB, UK Biobank project 31063 and
  [Karczewski, Gupta, Kanai et al. (2025)](https://doi.org/10.1038/s41588-025-02335-7).
  Retain the source, license and changes described above with downloads.
  Follow the linked UK Biobank terms. Do not attempt to identify participants.
  The data come without warranty. No endorsement is implied.
- Credit [UCSC](https://genome.ucsc.edu/license/) and
  [NCBI/NLM](https://www.ncbi.nlm.nih.gov/About/disclaimer.html).
  We merged hg19 ncbiRefSeq exons, joined ncbiRefSeqLink and counted distinct
  gene2pubmed links. The extract contains identifiers, mapping facts and
  counts. Both providers reserve third-party rights. We found no conflicting
  restriction for these fields. No literature text or reference genome is
  included.

## Arabidopsis rainfall

The [1001 Genomes policy](https://1001genomes.org/policy) restricts repackaging
during the waiting period. The [1,135-accession analysis](https://1001genomes.org/1135/datacenter)
has been published, so the waiting period has ended for this release.
The rainfall build repacks imputed binary calls for the 507 matched plants
and derives relatedness axes from the accompanying IBS matrix. Retain the
[consortium citation](https://doi.org/10.1016/j.cell.2016.05.063) and the
following acknowledgement. These sequence data were produced by the Weigel
laboratory at the Max Planck Institute for Developmental Biology.
Notify the project upon publication of analyses as requested.

Credit Moises Exposito-Alonso and Detlef Weigel for the
[field measurements](https://doi.org/10.6084/m9.figshare.6480599.v3)
and cite the [study](https://doi.org/10.1038/s41586-019-1520-9).
The [versioned DataCite record](https://api.datacite.org/dois/10.6084/m9.figshare.6480599.v3)
specifies CC BY 4.0. We selected the quality-filtered accessions and
single-plant treatments, scaled fitness within each treatment and
calculated four new scans.

Credit Tanya Berardini, Phoenix Bioinformatics, for the January 2023
[TAIR functional annotation data](https://doi.org/10.5281/zenodo.11054273).
The CC BY 4.0 deposit includes the Araport11 GFF3 file. We retain nuclear
genes with an mRNA, choose the longest exonic transcript and reformat
gene symbols, descriptions and positions for the viewer.

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) allows these
adaptations and redistribution with attribution. Keep these links and
change notices with the files. No endorsement is implied.

## Arabidopsis full panel

Only the rainfall build above uses the licensed field and TAIR deposits.
The local 11-trait panel uses the following separate sources.

[AraPheno](https://arapheno.1001genomes.org/faq/content/) requests citations
for the database, each phenotype and the original studies of
[flowering](https://doi.org/10.21958/study:12),
[plant architecture](https://doi.org/10.21958/study:38) and
[rainfall](https://doi.org/10.21958/study:34). The eleven phenotype DOI
records list no explicit license. Confirm coverage of derived scans and
cohort metadata. Check Araport11 gene models and descriptions separately.
[Ensembl](https://www.ensembl.org/info/about/legal/disclaimer.html) reserves
third-party restrictions.

## GEUVADIS ERAP2

The [Laub expression deposit](https://zenodo.org/records/15596289) and
[Gazal Phase 3 panel](https://zenodo.org/records/7768714) specify CC BY 4.0.
Credit both, link their records and license, cite
[GEUVADIS](https://doi.org/10.1038/nature12531) and
[1000 Genomes](https://doi.org/10.1038/nature15393) and describe the donor
matching, allele checks against [hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/README.txt),
regression and repacking.

Serve only the listed files under `geuvadis/`. The LD overview, six
regional resolutions, full table and effects table retain individual
genotypes in consistent order. The other files contain summary results,
metadata and indexes. Omit the redundant 524288 table and unused indexes.

## MAGE

Credit [Taylor and McCoy](https://zenodo.org/records/10535719) under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and cite the
[MAGE study](https://doi.org/10.1038/s41586-024-07708-2). We excluded both
columns in the sample swap notice, matched 494 public donors, selected
complete common SNPs and refitted seven expression traits. We converted
sex, five genotype PCs and 60 PEER factors into 66 adjustment axes.
The axes in `study.json` preserve donor-level information including the
sex contrast. They allow LD to use the same adjustment as the regressions.

Credit Broad and Sanger for the [Omni genotypes](https://www.internationalgenome.org/faq/what-types-of-genotyping-data-do-you-have/)
and cite [1000 Genomes](https://doi.org/10.1038/nature15393). We repacked
ALT counts into `mage/calls.bgz`. IGSR identifies the chip directory as
part of Phase 3. The [merge notes](https://1000genomes.s3.amazonaws.com/release/20130502/supporting/hd_genotype_chip/README_Omni25_2275samples_merge.txt)
describe the source arrays. We found no additional restriction on these
genotypes. The MAGE license applies to the expression deposit, not the array.
Serve the listed manifest, study, positions, calls, genes and seven scans.

### Conditions for each expression study

The [collection principles](https://www.internationalgenome.org/sample_collection_principles/)
describe public release of individual genetic data without personal identifiers
or medical information. The [Human Pangenome Reference Consortium](https://doi.org/10.1038/s41586-022-04601-8)
describes the 1000 Genomes consent for unrestricted data use.
[IGSR](https://www.internationalgenome.org/IGSR_disclaimer/) reports no
remaining project embargo. [EMBL-EBI](https://www.ebi.ac.uk/about/terms-of-use/)
places no additional redistribution restrictions beyond the original terms.
The builder checks every matched donor against the pinned
[public Phase 3 panel](https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel).
This decision covers only derived data for those public samples.

- Retain the credits, links, license and change notices for each study.
  The UCSC and NCBI/NLM conditions above apply to both studies.
- Keep sample labels, matching tables, raw covariates, individual expression
  measurements and source archives out of the release. Never attempt to
  identify donors. The files are linkable to public sample records and
  must not be described as anonymous.
- Before deployment, have the host confirm for each study that it permits
  this public individual-level material under its privacy rules. If the
  host classifies it as personally identifying, keep that study local.
  These conditions do not authorize any controlled-access material.

## Temperate rice

[Biscarini et al.](https://doi.org/10.1371/journal.pone.0155425) released the
[genotypes and measurements](https://zenodo.org/records/50803) under
[CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). The release
includes recoded calls for 107 exact matches, their genetic principal
components and seven new scans.

For `temperate-rice/genes.json.bgz`, credit NCBI and the US National Library
of Medicine. The [NCBI policy](https://www.ncbi.nlm.nih.gov/About/disclaimer.html)
permits distribution of molecular mapping data subject to third-party rights.
We found no conflicting restriction for the gene identifiers, strand and
gene and exon coordinates from [RefSeq on IRGSP-1.0](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_001433935.1/).
We selected one transcript per protein-coding gene and generated a type label.
Omit reference sequence, literature and third-party description text.
Keep the source and credit with the study. No endorsement is implied.

## Bread wheat

[Khan et al.](https://doi.org/10.3389/fgene.2022.982589) released the
[genotypes and pooled trait estimates](https://zenodo.org/records/6908338)
under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
The release includes recoded calls for 280 lines, their genetic principal
components and six new scans.

For `wheat/genes.json.bgz`, the [IWGSC release notice](https://www.wheatgenome.org/resources/sequences/all-iwgsc-data-related-to-iwgsc-refseq-v1.0-publicly-available-at-urgi)
allows unrestricted use of the v1.0 data including the v1.1 gene annotation
and requests acknowledgement. Credit the International Wheat Genome
Sequencing Consortium and [its reference publication](https://doi.org/10.1126/science.aar7191).
Credit Ensembl Plants release 60 as the provider. The
[Ensembl terms](https://www.ensembl.org/info/about/legal/disclaimer.html)
preserve third-party rights. We selected IWGSC high-confidence models only,
using one transcript per gene, identifiers, strand and coordinates.
No probe sequences, CerealsDB records, third-party descriptions or reference
sequence are included.

## Rice diversity · salt response

Credit [Campbell et al.](https://doi.org/10.1371/journal.pgen.1006823)
and [S1 File](https://doi.org/10.1371/journal.pgen.1006823.s025) for the
adjusted biomass means and salt-to-control ratios. Credit
[McCouch et al.](https://doi.org/10.1038/ncomms10532) for the HDRA
markers. We extracted only chromosome and position by assay ID from
Supplementary Software 1. Both publications license the material used
here under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Preserve these links, credits and transformation notes.

The authors deposited the calls in [GEO GSE71553](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71553).
[GEO](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) imposes no
distribution restrictions and preserves submitter rights. We found no
conflicting restriction for the deposited genotype calls. We use only
the RDP1 assay codes, excluding intensities and probe sequences. We joined
the public NSFTV numbers directly, selected 365 complete matches, recoded
21,135 common SNPs and calculated five genetic axes and six new scans.

The [RefSeq conditions](#temperate-rice) above apply to the identical
`rice-salt/genes.json.bgz`. The salt release uses none of the original
panel's Rice Diversity Project files or RAP-DB annotations.

## Rice diversity · original 11 traits

The build uses the [Rice Diversity Project](https://ricediversity.org/data/)
[HDRA panel](https://ricediversity.org/data/sets_hydra/), grain measurements,
sample map and [RDP1 phenotypes](https://ricediversity.org/data/sets/44kgwas/).
Credit [McCouch et al.](https://doi.org/10.1038/ncomms10532) and
[Zhao et al.](https://doi.org/10.1038/ncomms1467). We retain genotype counts,
adjustment axes and eleven association scans. Raw phenotypes are omitted.

The authors also deposited the array in [GEO GSE71553](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE71553).
All 18,481,518 retained calls matched the GEO matrix. The
[GEO policy](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html) imposes
no NCBI restriction on redistribution and preserves submitter rights.
The comparison uses Cornell's marker coordinates, allele order and accession
mapping. It cannot establish permission for the combined files.

Ask the [Rice Diversity Project](mailto:ricediversity@cornell.edu) whether we may host
33,121 markers across 558 accessions, the derived axes and the eleven scans.
Check RAP-DB 2022-09-01 models supplied through Ensembl Plants and description
sources separately. [NARO](https://www.naro.go.jp/english/contents/terms-of-use.html)
allows reuse of its own site content with credit and change notices, subject
to dataset-specific terms and third-party rights. Confirm the scope for this
release or use independently cleared gene annotations.

## Fruit fly

The [DGRP downloads](https://quantgenet.msu.edu/dgrp/downloads.html) do not
establish permission to redistribute repacked genotypes and derived adjustment
data. Keep this study local. Cite [Mackay et al.](https://doi.org/10.1038/nature10811).
[FlyBase](https://wiki.flybase.org/wiki/FlyBase%3AAbout) licenses its own
annotations under CC BY 4.0. Credit FlyBase and identify transcript selection
and coordinate conversion.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

The release inventory covers the four direct Pan-UKB paths, the named files under
`geuvadis/` and `mage/` subject to their separate conditions, and
the files listed under `arabidopsis-rainfall/`, `rice-salt/`, `temperate-rice/`
and `wheat/`.
For each of those plant studies, serve
`example.json`, `study.json`, `positions.bin`, `calls.bgz`, `genes.json.bgz`
and the listed trait scans. Keep these notices and the per-study credits
accessible. Other study data and caches remain local.

Reviewed: 2026-12-26
