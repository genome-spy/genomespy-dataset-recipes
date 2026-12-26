# Data rights review

## Scope

This review covers all [listed inputs](provenance.json), genotype extracts,
covariate projections, summary statistics, gene annotations, LD arrays and
display subsets. The code and the data have separate terms.

## Evidence and conditions

- **Rice and fly.** The [Rice Diversity Project](https://ricediversity.org/data/),
  [RDP1](https://ricediversity.org/data/sets/44kgwas/) and
  [DGRP](https://quantgenet.msu.edu/dgrp/downloads.html) supply genotypes,
  phenotypes and adjustment data. The download pages do not establish
  permission to redistribute all of the repacked calls. Resolve that before
  hosting. Cite [McCouch et al.](https://doi.org/10.1038/ncomms10532),
  [Zhao et al.](https://doi.org/10.1038/ncomms1467) and
  [Mackay et al.](https://doi.org/10.1038/nature10811).
- **Arabidopsis.** Follow the [1001 Genomes policy](https://1001genomes.org/policy)
  on acknowledgement, citation and publication notification. Credit the
  Weigel laboratory and [the consortium](https://doi.org/10.1016/j.cell.2016.05.063).
  Check the terms of each contributing [AraPheno](https://arapheno.1001genomes.org/)
  study before combining and hosting phenotype-derived results with imputed calls.
- **Human expression.** The deposits by [Taylor and McCoy](https://zenodo.org/records/10535719),
  [Laub](https://zenodo.org/records/15596289) and
  [Gazal](https://zenodo.org/records/7768714) specify
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Retain credit,
  license and record links and identify the sample matching, filtering,
  regression and repacking. Follow [IGSR reuse guidance](https://www.internationalgenome.org/IGSR_disclaimer/)
  for Omni and Phase 3 data. Cite [MAGE](https://doi.org/10.1038/s41586-024-07708-2),
  [GEUVADIS](https://doi.org/10.1038/nature12531) and
  [1000 Genomes](https://doi.org/10.1038/nature15393). Donor names and
  raw expression stay out of the outputs. The individual genotype columns
  and adjustment axes can still be identifying. Review that linkage separately
  before any hosting.
- **LDL.** Retain the [Pan-UKB terms and credit](https://pan.ukbb.broadinstitute.org/downloads/index.html)
  including UK Biobank project 31063. Identify the EUR filtering and cite
  [Pan-UKB](https://doi.org/10.1038/s41588-025-02335-7). The viewer uses
  upstream summary statistics and [LD blocks](https://pan.ukbb.broadinstitute.org/docs/ld/index.html).
  Confirm the terms cover redistribution of the normalized, rechunked signed
  matrices before hosting the cache. No individual UK Biobank calls are used.
- **Reference data.** Credit [Ensembl](https://www.ensembl.org/info/about/legal/disclaimer.html),
  RAP-DB, FlyBase, Araport, [UCSC](https://genome.ucsc.edu/license/) and
  [NCBI/NLM](https://www.ncbi.nlm.nih.gov/About/disclaimer.html).
  Retain contributing database notices. Check third-party rights for
  descriptions, reference sequence and transcript annotations. Only counts
  of [NCBI Gene publication links](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/gene-processing/geneftp/)
  enter the label scores.

## Decision

Local-only: unresolved.

Review each study independently before redistribution. No files in this
combined build are approved for upload.

Reviewed: 2026-12-19
