# Data-rights review

## Scope

`chromatin-states.bb` is a repackaging of the complete set of 66 publicly
released mouse ENCODE state tracks distributed by UCSC. It preserves source
state calls and drops their BED9 display fields. `samples.tsv` contains
derived state coverage statistics and condition means for two genes from 24
released ENCODE RNA-seq files. `gencodeGenes-mm10.tsv` is the unchanged
GENCODE M25 annotation artifact from the MCCA GenomeSpy recipe release.
`state-coverage.tsv` records genome-wide covered base counts from the same
released ENCODE state tracks.
The pinned inputs and generated artifacts are listed in
[`provenance.json`](provenance.json).

## Evidence and interpretation

ENCODE releases its public datasets for unrestricted use. UCSC permits use
and redistribution of the underlying browser data with credit to UCSC and
the original contributors, subject to track-specific terms. The mouse
ChromHMM track identifies the ENCODE consortium, the Bing Ren lab, and the
segmentation contributors. Its description gives no additional reuse terms.
[ENCODE data-use policy](https://www.encodeproject.org/about/data-use-policy/),
[UCSC conditions of use](https://genome.ucsc.edu/conditions.html),
[UCSC mouse ChromHMM track](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=mm10&g=encode3RenChromHmm)

GENCODE makes its annotations available as open-access data. The MCCA
gene track transforms those annotations and uses NCBI Gene mappings and
factual PubMed link counts to score labels. Its rights review covers the
identical artifact reused here.
[GENCODE data access](https://www.gencodegenes.org/pages/data_access.html),
[NCBI policy](https://www.ncbi.nlm.nih.gov/About/disclaimer.html),
[MCCA rights review](https://github.com/genome-spy/genomespy-dataset-recipes/blob/332232376c31c7ae7a2fe4299a6342602a579aef/recipes/mcca-cell-line-atlas-mm10/RIGHTS.md)

The Gorkin and He papers provide scientific context. Bookmark notes
describe the comparisons in original prose and cite the relevant panels.
[Gorkin et al. (2020)](https://doi.org/10.1038/s41586-020-2093-3),
[He et al. (2020)](https://doi.org/10.1038/s41586-020-2536-x)

## Conditions

- Credit the ENCODE Consortium, the Bing Ren laboratory for the chromatin
  data, Iros Barozzi and colleagues for the ChromHMM analysis, and David
  Gorkin and Yanxiao Zhang for supplying the UCSC tracks.
- Credit the UCSC Genome Browser for the track distribution and the mm10
  chromosome sizes, the Barbara Wold laboratory for RNA-seq, GENCODE
  M25 for gene annotations, and NCBI/NLM for Gene and PubMed label scores.
- Include the exact UCSC files and contributing RNA-seq experiment and file
  accessions from the provenance manifest in the release record.
  [ENCODE citation guidance](https://www.encodeproject.org/help/citing-encode/)
- Cite the chromatin atlas and companion transcriptome paper when
  presenting findings.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

Reviewed: 2026-11-24
