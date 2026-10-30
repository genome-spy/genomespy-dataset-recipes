# Data-rights review

## Scope

This review covers the combination of chromosome-1 derivatives of 256 released
ENCODE mouse histone ChIP-seq BigWigs into one Figwig with embedded factual track
metadata. The Figwig is the only accepted data output and publication artifact.
The precise contributing accessions and generated artifacts are recorded in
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

## Conditions

- Credit the ENCODE Consortium and the Bing Ren laboratory, identify contributing
  ENCODE experiment and file accessions, and cite the fetal chromatin atlas.
- Cite the current ENCODE consortium reference when presenting analyses based on
  these data, following the linked ENCODE citation guidance.
- State that GenomeSpy preparation extracted mm10 chr1 and combined the native
  signals into Figwig; these are derivatives rather than unchanged whole-genome
  source files.
- Attribute Gorkin et al. and link CC BY 4.0 when reusing the adapted source-panel
  selection, stating that records were selected and reformatted.
- Preserve the distinction between source data and repository-authored CC0
  material. Do not imply endorsement by ENCODE or the authors.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

The decision covers the accepted chr1 Figwig identified in `provenance.json`.
Local preparation does not upload or publish it.

Reviewed: 2026-10-30 (publication scope narrowed to the Figwig).
