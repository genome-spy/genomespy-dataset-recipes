# Data rights for the GEUVADIS ERAP2 example

## Scope

The [input and output inventory](provenance.json) covers the expression
matrix, the European Phase 3 PLINK panel, hg19 sequence, RefSeq models
and NCBI gene-to-publication links. The Arrow file contains a
subset of association results. The indexed tables contain derived scores
and individual genotype dosages for matched samples. They omit sample
labels and expression measurements. The dosage strings preserve individual
genotypes in a consistent order and must not be described as anonymous.

## Evidence and interpretation

- David Laub’s [Geuvadis Lappalainen et al. 2013](https://zenodo.org/records/15596289)
  distributes the gene expression file from E-GEUV-3 under CC BY 4.0.
  This recipe extracts ERAP2 expression and calculates marginal associations.
- Steven Gazal’s [S-LDSC reference files](https://zenodo.org/records/7768714)
  distribute the Phase 3 PLINK archive under CC BY 4.0. The recipe selects
  344 matching donors and complete polymorphic SNPs, encodes allele counts
  and selects representative variants at seven resolutions.
- [IGSR](https://www.internationalgenome.org/IGSR_disclaimer/) describes
  the 1000 Genomes Project data as available without embargo and requests
  citation. The two records supply the licensing evidence for expression and genotypes.
- [UCSC's terms](https://genome.ucsc.edu/license/) permit reuse of downloaded
  data subject to source restrictions. We use the [hg19 reference](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/)
  to orient alleles and the ncbiRefSeq and ncbiRefSeqLink tables to merge
  exon intervals and annotate overlapping genes.
- [NCBI's policy](https://www.ncbi.nlm.nih.gov/About/disclaimer.html)
  permits redistribution of molecular mapping data subject to third-party
  rights. The gene track includes RefSeq coordinates and counts of links
  from [NCBI Gene](https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/gene-processing/geneftp/)
  to PubMed. It contains no abstracts or publication text.

## Conditions

Retain attribution to both deposits and links to their records, identify
the transformations above, and provide the
[CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/).
Cite [Lappalainen et al. (2013)](https://doi.org/10.1038/nature12531)
and the [1000 Genomes Project Consortium (2015)](https://doi.org/10.1038/nature15393).
Acknowledge UCSC and NCBI/NLM for the reference and annotations.
Repository CC0 applies only to original recipe material. Do not distribute
donor identifiers, matching tables or individual expression values.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

Reviewed: 2026-12-18
