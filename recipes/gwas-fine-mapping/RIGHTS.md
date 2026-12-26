# GWAS Viewer redistribution review

Each decision applies only to the named outputs in the
[recipe inventory](provenance.json). An example can be built locally without
being eligible for public hosting.

| Example | Public hosting | Scope or remaining question |
| --- | --- | --- |
| Pan-UKB LDL | Eligible with conditions | Direct mode only. Serve the four files below. |
| Pan-UKB regional cache | Local only | Confirm reuse of the LD matrices and variant table. |
| Arabidopsis | Local only | Check derived trait results and Araport11 annotations. |
| GEUVADIS ERAP2 | Local only | Review public distribution of donor-level dosages. |
| MAGE | Local only | Check Omni reuse and donor-level data. |
| Rice | Local only | Calls verified against GEO. Check mapping and reuse terms. |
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

## Arabidopsis

The [1001 Genomes policy](https://1001genomes.org/policy) restricts repackaging
during the waiting period. The [1,135-accession analysis](https://1001genomes.org/1135/datacenter)
has been published. Acknowledge the Weigel laboratory at the Max Planck
Institute for Developmental Biology, cite the
[consortium](https://doi.org/10.1016/j.cell.2016.05.063) and follow its
publication notification request.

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
regression and repacking. Review the 344 donor columns in the LD overview,
regional tables and full-resolution `effects.tsv.bgz` before public release.

## MAGE

Credit [Taylor and McCoy](https://zenodo.org/records/10535719) under CC BY 4.0,
link the deposit and license, cite [MAGE](https://doi.org/10.1038/s41586-024-07708-2)
and describe the sample exclusions, matching and adjustment. Confirm the
[Omni panel](https://1000genomes.s3.amazonaws.com/release/20130502/supporting/hd_genotype_chip/README_Omni25_2275samples_merge.txt)
terms for repacked calls. Review both `calls.bgz` and the adjustment axes in
`study.json` for the 494 matched donors.

For both expression studies, [IGSR](https://www.internationalgenome.org/IGSR_disclaimer/)
reports no embargo and asks users to check specific collection terms.
[Consent principles](https://www.internationalgenome.org/sample_collection_principles/)
support scientific sharing. Removing labels alone does not establish anonymity.
Keep donor identifiers, joins and individual expression out of public files.
Assess identifiability and the basis for unrestricted downloads with the host.
The reference credits above apply to both studies.

## Rice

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

Only the four Pan-UKB direct paths listed above and their release notices
are eligible. All other study outputs and caches remain local.

Reviewed: 2026-12-26
