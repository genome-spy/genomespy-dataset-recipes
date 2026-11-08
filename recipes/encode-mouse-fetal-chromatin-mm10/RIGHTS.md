# Data-rights review

## Scope

This review covers the combination of chromosome-1 derivatives of 256 released
ENCODE mouse histone ChIP-seq BigWigs into one Figwig with embedded factual
track metadata, the whole-genome ENCODE4 mm10 cCRE registry distributed by UCSC,
the UCSC mm10 `cytoBandIdeo` table, and the GENCODE M25 gene-model annotation
reused from the MCCA recipe's accepted v1 reference artifact. The precise
contributing accessions and accepted artifacts are recorded in
`provenance.json`.

The Gorkin et al. source workbook is a reproducibility input for selecting the
tissue-stage and histone-mark panel. The recipe does not redistribute the
workbook, article figures or article text. BigWig intermediates and legacy TSVs
may remain locally for testing but are outside this release's publication scope.

## Evidence and interpretation

ENCODE's [data-use policy](https://www.encodeproject.org/about/data-use-policy/)
and the authoritative NHGRI
[ENCODE external-user policy](https://www.genome.gov/Pages/Research/ENCODE/ENCODE_Data_Use_Policy_for_External_Users_03-07-14.pdf)
permit unrestricted use of released data. ENCODE's
[citation guidance](https://www.encodeproject.org/help/citing-encode/) and
[portal FAQ](https://www.encodeproject.org/help/faq/) request consortium,
producing-laboratory and accession attribution. The accepted signal inputs are
released files from the Bing Ren laboratory fetal chromatin atlas. These terms
support redistribution of the chr1 extracts, lossless signal conversion and
factual metadata under the attribution conditions below.

The Gorkin et al. atlas,
DOI [10.1038/s41586-020-2093-3](https://doi.org/10.1038/s41586-020-2093-3),
and supplementary materials are distributed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), as identified in the
CaltechAUTHORS [publication record](https://authors.library.caltech.edu/records/bbq8c-fbs42).
The selected experiment identifiers and condition labels are factual records;
attribution identifies the selection and reformatting.

The ENCODE4 cCRE registry is released ENCODE data covered by the same
unrestricted-use policy. The UCSC
[track record](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=mm10&g=cCREs)
identifies it as the ENCODE Registry version 4 for mm10. The unchanged BigBed is
distributed in UCSC's
[mm10 ENCODE4 directory](https://hgdownload.soe.ucsc.edu/gbdb/mm10/encode4/ccre/).
UCSC's [data licensing statement](https://genome.ucsc.edu/license/) permits
public and commercial reuse of raw tables and binary files, subject to their
source restrictions. This also covers the unchanged UCSC mm10 `cytoBandIdeo`
table; no additional restriction was identified for either track.

The GENCODE
[data-access page](https://www.gencodegenes.org/pages/data_access.html) states
that GENCODE data are open access. The gene track contains transformed GENCODE
mouse M25 gene and exon models and factual NCBI PubMed identifier counts. NCBI's
[data-use policy](https://www.ncbi.nlm.nih.gov/About/disclaimer.html) places no
restriction on use or distribution of its molecular data while retaining the
caveat about third-party rights. This recipe gzips the accepted MCCA reference
annotation and records its source release and commit. See the
[MCCA rights record](../mcca-cell-line-atlas-mm10/RIGHTS.md) for the supporting
annotation assessment.

## Conditions

- Credit the ENCODE Consortium and the Bing Ren laboratory, identify
  contributing ENCODE experiment and file accessions, and cite the fetal
  chromatin atlas.
- Cite the current ENCODE consortium reference when presenting analyses based on
  these data, following the linked ENCODE citation guidance.
- State that GenomeSpy preparation extracted mm10 chr1 and combined the native
  signals into Figwig; these are derivatives rather than unchanged whole-genome
  source files.
- Attribute Gorkin et al. and link CC BY 4.0 when reusing the adapted
  source-panel selection, stating that records were selected and reformatted.
- Credit the ENCODE Consortium, Weng laboratory and UCSC for the ENCODE4 mm10
  cCRE registry; identify the registry version and its combined-biosample scope.
- Credit UCSC for the mm10 `cytoBandIdeo` table and identify GENCODE mouse M25,
  NCBI Gene/PubMed mappings, and the MCCA recipe's reference-annotation
  preparation for the reused gene models. Preserve NCBI/NLM acknowledgments and
  disclaimers.
- Preserve the distinction between source data and repository-authored CC0
  material. Do not imply endorsement by ENCODE or the authors.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

The decision covers the accepted chr1 Figwig and three mm10 reference artifacts
identified in `provenance.json`. Local preparation does not upload or publish
them.

Reviewed: 2026-11-05 (mm10 reference annotations added to the accepted dataset).
