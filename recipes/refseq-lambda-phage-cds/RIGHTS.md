# Data-rights review

## Scope

The input is the NC_001416.1 RefSeq record dated 2023-01-11, preserved in the
pinned tutorial fixture identified in `provenance.json`. The output is a reduced
extract of CDS coordinates, strands, identifiers, and product names. It excludes
sequence, translations, literature text, and third-party software or artwork.

## Evidence and interpretation

NCBI's authoritative [Molecular Data Usage policy](https://www.ncbi.nlm.nih.gov/About/disclaimer.html)
allows use and distribution of its molecular data without NCBI-imposed
restrictions, while retaining the caveat that submitters may assert rights.
The [reference record](https://www.ncbi.nlm.nih.gov/nuccore/NC_001416.1) identifies
this non-human viral genome as RefSeq, derived from J02459. No conflicting
dataset-specific restriction was found in the pinned record.

This supports redistribution of the small factual annotation extract. The
fixture's public availability alone is not the permission basis; its role is
to preserve the exact RefSeq annotation snapshot used by the prototype.

## Conditions

- Acknowledge NCBI/NLM and identify NC_001416.1 and the pinned source snapshot.
- Link to the NCBI policy, including its disclaimer and submitter-rights caveat.
- Describe the JSON as a coordinate-normalized CDS extract, not an NCBI export.
- Do not imply NCBI endorsement or that repository CC0 licenses the data.

## Decision

Eligible for GenomeSpy-managed hosting under the conditions above.

Reviewed: 2026-10-23
