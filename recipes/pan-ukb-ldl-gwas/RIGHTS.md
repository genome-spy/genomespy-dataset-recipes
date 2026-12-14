# Data rights for the LDL example

## Scope

The [input and output inventory](provenance.json) covers four inputs.
The Arrow overview and additional association records are reduced Pan-UKB
results. The indexed dosage strings are transformed reference genotypes,
including a dense extract and seven subsets selected by association score.
Gene records combine hg19 annotations with label scores. Tabix indexes
accompany the corresponding extracts.

## Evidence and interpretation

- [Pan-UKB downloads and terms](https://pan.ukbb.broadinstitute.org/downloads/index.html)
  identify the GWAS results as CC BY 4.0, request attribution to Pan-UKB and
  UK Biobank, and describe obligations for users. This recipe uses the public
  EUR summary statistics for biomarker 30780 (both sexes, inverse rank normal
  transformation). It contains no UK Biobank individual-level records.
- Steven Gazal's [S-LDSC reference files, version 1](https://zenodo.org/records/7768714)
  license the reference archive under CC BY 4.0. The
  [IGSR data reuse statement](https://internationalgenome.org/IGSR_disclaimer/)
  confirms that 1000 Genomes Project data are available without embargo.
  The dosage strings preserve sample order and individual calls even though
  the output omits identifiers.
- [UCSC conditions](https://www.genome.ucsc.edu/conditions.html) direct users
  to the annotation provider. The [NCBI data policy](https://www.ncbi.nlm.nih.gov/About/disclaimer.html)
  places no additional NCBI restrictions on distribution of molecular data,
  while noting possible third-party rights. The gene coordinates and exon
  structure come from the UCSC hg19 ncbiRefSeq table.
- The [GenomeSpy RefSeq example](https://genomespy.app/docs/examples/genomic-data/refseq-genes/)
  describes citation-count scores. We use only symbols and scores from its
  release 232 file. The example supplies no separate redistribution terms for
  those scores.

## Conditions

Credit UK Biobank (project 31063), Pan-UKB and
[Karczewski, Gupta, Kanai et al.](https://doi.org/10.1038/s41588-025-02335-7),
Steven Gazal and the [1000 Genomes Project Consortium](https://doi.org/10.1038/nature15393).
Link the sources and [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/),
retain applicable notices and identify the filtering, matching, sampling,
recoding and compression. Acknowledge NCBI RefSeq, UCSC and GenomeSpy for
the gene track. Observe applicable data-use and privacy requirements.

## Decision

Local-only: unresolved.

Confirm permission to redistribute the citation-count scores or replace
them with an independently licensed source before hosting the bundle.
The recipe's CC0 dedication does not extend to datasets.

Reviewed: 2026-12-14
