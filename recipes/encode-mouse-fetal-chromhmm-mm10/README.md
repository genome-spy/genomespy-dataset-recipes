# Mouse fetal chromatin states

This recipe combines the 66 pooled mouse ENCODE ChromHMM profiles served by
UCSC into a single indexed BigBed on GRCm38/mm10. It covers 12 tissues at
available stages from E11.5 through birth (P0). GenomeSpy can fetch a locus
across the whole cohort with one data source and let users filter, sort, and
compare tissue-stage profiles in SampleView.
[UCSC track description](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=mm10&g=encode3RenChromHmm)

## Run

From this recipe directory, use Python 3.12 or later, `uv`, a system `sort`,
and the UCSC Kent utilities `bigBedToBed` and `bedToBigBed`. The accepted build
used Kent v506. Place the utilities on `PATH` or pass their directory with
`--ucsc-bin-dir`. Allow approximately 4 GiB for the cached inputs, temporary
BED files, and output.
[UCSC utilities](https://hgdownload.soe.ucsc.edu/admin/exe/)

```sh
uv run --script scripts/prepare.py
uv run --script scripts/prepare.py --verify-only
```

The script checks input sizes and SHA-256 hashes against
[`provenance.json`](provenance.json), retains source interval boundaries and
state codes, appends a stable sample ID, then sorts by chromosome and start.
It copies the pinned GENCODE M25 annotation from the MCCA recipe release
and validates the three bookmark regions and output hashes before replacing
local artifacts.

## Outputs

| File | Contents |
| --- | --- |
| `output/chromatin-states.bb` | Genome-wide `BED4+1` with `chrom`, `chromStart`, `chromEnd`, `name` (original state mnemonic), and `sample`. The accepted build contains 21,327,234 intervals and is 123,021,125 bytes (123 MB). |
| `output/samples.tsv` | One row per tissue-stage profile, its display name, percentages of segmented bases assigned strong-enhancer or Polycomb states, and optional Gata4 and Ascl1 expression in TPM. |
| `output/gencodeGenes-mm10.tsv` | 55,274 canonical mm10 GENCODE M25 gene models with compressed exons and NCBI PubMed scores for label placement. |
| `output/state-coverage.tsv` | Genome-wide called base counts for each of the 66 profiles and 15 states, used for the pooled S1 background. |

Intervals use zero-based, half-open coordinates. Sample IDs such as
`ForebrainE12` join the BigBed to the metadata TSV. Strong-enhancer coverage
combines `En-Sd` and `En-Sp`. Polycomb coverage uses `Hc-P`. The denominator
for each fraction is the sum of segment lengths in that profile. Expression
is the arithmetic mean of two bulk RNA-seq biological replicates for each
of 12 matched tissue-stage conditions. Blank expression cells indicate
unavailable data in this recipe. ENCODE pooled the histone ChIP-seq
replicates before segmentation, and the RNA-seq join is by tissue and stage.
[He et al. (2020)](https://doi.org/10.1038/s41586-020-2536-x)

## GenomeSpy sketch

Open [`specs/overview.json`](specs/overview.json) with GenomeSpy App. The four
artifacts are loaded from `../output/`. Serve the directory with HTTP byte
range support for the BigBed. The GenomeSpy repository's local App dev server
supports ranges.

Use the state legend to highlight intervals, and the metadata view to sort or
filter the rows. The sketch renders state segments when the visible span is
up to 4 Mb. The gene track beneath SampleView shows searchable symbols,
strand, and exons from the [MCCA gene annotation track](../mcca-cell-line-atlas-mm10/specs/gencode-genes.json).

- **Gata4 across developing tissues.** The opening view groups 19 profiles
  by tissue. S1 compares each group's state frequencies with one genome-wide
  background pooled across the selected profiles. Choose Frequency in the
  Group summary control to show the fraction of called profiles for each
  state. Press E over a row to inspect individual profiles.
- **Gata4 in the embryonic heart.** Compares E12.5 heart,
  forebrain, and limb. The heart has an active promoter and 32 kb of
  strong-enhancer segments. The forebrain and limb transcription start
  sites carry Polycomb repression. [Gorkin et al., Figure 2b](https://www.nature.com/articles/s41586-020-2093-3#Fig2)
- **Hopx during lung development.** Four lung profiles show strong-enhancer
  coverage in the window increasing from 0 to 2.8 kb. The bookmark shows the
  ChromHMM layer of the comparison. [Gorkin et al., Figure 3g](https://www.nature.com/articles/s41586-020-2093-3#Fig3)
- **Ascl1 in the embryonic forebrain.** The active forebrain promoter and
  14.6 kb of strong-enhancer segments contrast with the bivalent promoter in
  E12.5 heart and limb. [Gorkin et al., Figure 4c](https://www.nature.com/articles/s41586-020-2093-3#Fig4)
- **All 66 tissue-stage profiles.** Resets the filters and returns to Gata4
  for comparison across tissues and stages.

## Data rights

The transformed files are eligible for GenomeSpy-managed hosting with
attribution under [`RIGHTS.md`](RIGHTS.md). The proposed release root is
`https://data.genomespy.app/datasets/encode-mouse-fetal-chromhmm-mm10/v3/`.
