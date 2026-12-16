# GLASS glioma copy number, amplicons and structural variants

[GLASS v9](https://ampliconrepository.org/api/v1/projects/6af24fe23dbb2718e062b512/) provides genome-wide
CNVkit segments and AmpliconClassifier 2.0.1 calls for 140 primary and recurrent
glioma samples on GRCh37. It includes 81 samples without a classified feature
and 39 with ecDNA, making it useful for the comparisons in
[AmpliconRepository #702](https://github.com/AmpliconSuite/AmpliconRepository/issues/702).
The project reports coverage and other selection criteria. This is a mixed,
longitudinal glioma series with 70 case prefixes, not a population survey or
a GBM-only cohort. See the [project publication](https://pubmed.ncbi.nlm.nih.gov/39402156/).

## Run locally

From the repository root, with uv and internet access, run

```sh
uv run --script recipes/ampliconrepository-glass/scripts/prepare.py
python3 -m http.server 8765 --bind 127.0.0.1 --directory recipes/ampliconrepository-glass
```

Open [the demo](http://127.0.0.1:8765/specs/). The App loads from jsDelivr.
The script caches the single project archive and UCSC tables in `download/`,
checks hashes and regenerates `output/`. See [provenance](provenance.json).

## Try it

1. Right-click the ecDNA metadata column and choose **Group → By ecDNA**.
   The red and blue summaries show gain and loss fractions above and below
   zero. In **View settings → Gain / loss**, adjust the inclusive thresholds.
   Drag the copy-number gradient to hide heatmap segments outside the selected
   range. Summaries, amplicons and SVs stay unchanged.
   The lower bound is inclusive and the upper bound exclusive.
   Drag to the top to include CN ≥ 12. Double-click the gradient to reset.
2. Search **EGFR**. Right-click a segment and choose **cn → Sort → Descending**.
   Hover a row and press **E** for closeup. Inspect the heatmap and the thin
   classification strip separately. Press **E** again to return.
3. At hg19 chr7 position 55,100,001, gains occur in 29/39 ecDNA-positive and
   45/101 negative samples. Filter visit to Recurrence 1 for 12/16 and 21/52.
   Undo the filter and search **CDKN2A**. At chr9 position 21,975,001, losses
   occur in 26/39 and 27/101. These are one-based point checks at default
   thresholds. ecDNA status applies anywhere in the sample.
4. For a breakpoint example, reload and search `chr7:53,000,000-58,000,000`.
   Press Escape to leave search, then press **E** over the rows about
   four-fifths down the cohort. Compare TCGA-06-0211-R1 and TCGA-06-0211-TP.
   Black arcs connect breakpoints. The feet point into retained sequence. Hover
   for read support, orientation and classes, or click to highlight a junction
   in gold. Arcs extend into neighboring rows and fade with distance
   from their feet. Use the feet to identify the originating sample.
   **View settings → Amplicon SVs** controls visibility, fade distance, opacity,
   stroke width, foot length and whether to show arcs in compact rows.
   Fade distance changes the visible extent while preserving arc curvature.
5. **Shift-drag** across sample rows to brush a genomic interval. Red arcs
   have at least one breakpoint inside the brush. Arcs that only span it
   keep their usual styling. Matches remain visible in compact rows.
   Drag an edge or use Shift + wheel over the brush to resize it. Click
   outside to clear. Brushing leaves the cohort and frequencies unchanged.

## Data and interpretation

- `samples.tsv` retains full IDs and short labels. TP, R1 and R2 indicate
  primary and successive recurrences. Counts distinguish 289 AA amplicons
  from 293 classified features. Status includes 73 LowCN features, including
  six ecDNA features and the sole BFB. NA placeholders contribute zero.
- `source` uses the GLSS or TCGA prefix and `caseId` joins two visits. The
  class flags can overlap. `complex` denotes Complex-non-cyclic and
  `anyAmplicon` requires at least one classified feature.
- Group by `ecDNATrajectory` to compare primary and recurrent ecDNA calls.
  Both rows carry the same case-level label. Of 64 cases with a primary,
  41 were negative at both visits, 13 positive at both, 7 positive only at
  primary and 3 positive only at recurrence. Two comparisons use R2 because
  R1 is absent. Six R1/R2 pairs are labeled **No primary**. Detection can
  vary with sampling. Frequencies still count specimens.
- `copy-number-segments.tsv.gz` preserves CNVkit BED values. Diploid CN 2 is
  near white. Color saturates at 12. No purity, ploidy or sex adjustment is
  applied, so interpret X and Y cautiously. Unweighted coverage counts disjoint
  segments at CN ≥ 2.5 or ≤ 1.5 divided by all samples in each current group.
  Gaps count toward neither numerator and can depress frequencies. Autosomal
  coverage is 93.6–93.8% per sample.
- `amplicons.tsv.gz` has 470 BED intervals. Join sample and featureId with an
  underscore for the original ID. Oncogenes describe the entire feature.
  Features can overlap or contain multiple spans. The strip widens narrow
  marks to two pixels and overlapping marks can obscure each other. No class
  frequency is shown because categoricalCoverage counts intervals.
- `structural-variants.tsv.gz` holds 907 unique oriented junctions across 59
  samples, including 47 interchromosomal links. `svCount` counts only records
  in the archive's per-amplicon SV summaries. Zero cannot rule out other SVs.
  Each junction ID combines the amplicon and one-based summary row within
  that sample. Feature classes are upstream labels, sometimes multiple or
  unknown. Both endpoints, signs and read support are checked against the
  corresponding AA graph. For plotting, a minus endpoint uses the reported
  position and a plus endpoint adds one to place it at the right boundary.
  Endpoints follow hg19 axis order. Each strand stays with its boundary,
  and orientation reads left to right. The 902 arcs run left to right.
  Five foldbacks with coincident ends appear as points with directional feet.
  The App formats loci as one-based positions.
- Coordinates are zero-based, half-open on chr1–22, X and Y. Two terminal
  feature ends on chr1 and chr19 were trimmed by one base. No liftover.
  `bands.tsv` and `genes.tsv.gz` use [UCSC hg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/)
  cytoBand and NCBI RefSeq refGene. Gene labels highlight selected glioma
  loci. The longest transcript per symbol and chromosome represents each gene.

The strand-directed feet use the rule-offset approach from
[Wakhan Viewer](https://github.com/genome-spy/wakhan-viewer/blob/main/src/visualization/specs/structural-variants.json).
The layout, annotation tracks and summary design adapt the CC0
[GenomeSpy paper specification](https://github.com/genome-spy/genomespy-paper-2024-spec).
[Rights](RIGHTS.md) permit attributed extracts under the stated conditions.
The proposed release root is https://data.genomespy.app/datasets/ampliconrepository-glass/v4/.
