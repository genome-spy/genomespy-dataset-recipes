# Data-rights review

## Scope

This decision covers `output/gm12878-dpnii-cis.hic`, the cis-only hg19 matrix
rebuilt from `GSE63525_GM12878_insitu_DpnII_combined_30.hic`.

## Evidence and interpretation

NCBI imposes no restrictions on molecular data reuse or distribution and
declines deposits with requested reuse restrictions. Submitters retain any
rights they hold. [NCBI Molecular Data Usage policy](https://www.ncbi.nlm.nih.gov/About/disclaimer.html#molecular-data-usage)
· [GEO GSE63525](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63525)

The Aiden lab released five hg19 MAPQ 30 replicate matrices for this DpnII
experiment through ENCODE. Its policy allows unrestricted use of released
data. [ENCODE ENCSR968KAY](https://www.encodeproject.org/experiments/ENCSR968KAY/)
· [ENCODE data-use policy](https://www.encodeproject.org/about/data-use-policy/)

We decoded the built file and those five released files at 5 kb, summed the
ENCODE counts by chromosome and unordered bin pair, and compared the union of
nonzero cells. All 78,163,024 pixels across 25 chromosomes matched exactly.
The recipe computes the coarser levels, cis-only overview, and balancing
vectors from those same counts. This establishes the basis for applying the
ENCODE release terms to the scientific content of the rebuilt file.

## Conditions

- Credit Rao et al. (2014), GEO GSE63525, the ENCODE Consortium, and the
  Aiden lab at Baylor College of Medicine. Cite ENCSR968KAY and the five
  file accessions recorded in `provenance.json`. [ENCODE citation guidance](https://www.encodeproject.org/help/citing-encode/)
- Identify the output as a cis-only derivative with recalculated normalization.
- Keep the data rights separate from the repository’s CC0 dedication for code
  and documentation.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

Reviewed: 2026-11-26
