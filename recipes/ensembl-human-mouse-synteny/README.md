# Human–mouse synteny from Ensembl Compara

These small tables let GenomeSpy draw a whole-genome comparison with one rule
per syntenic region. Each row retains the Ensembl region ID and both strands
so readers can trace a segment to the source analysis.

## Why these analyses

[Ensembl Compara](https://jun2026.archive.ensembl.org/info/genome/compara/synteny.html)
groups ordered alignments into blocks and links nearby groups. Its published
blocks have the scale needed for a whole-genome plot without choosing a local
threshold or inferring blocks from chain spans.

| Human and mouse | Ensembl Compara tables | Synteny analysis | Local example |
| --- | --- | --- | --- |
| GRCh38 and GRCm38 | [Release 102](https://ftp.ensembl.org/pub/release-102/mysql/ensembl_compara_102/) | 10080 | [Whole-genome overview](specs/overview.json) |
| GRCh38 and GRCm39 | [Release 116](https://ftp.ensembl.org/pub/release-116/mysql/ensembl_compara_116/) | 10444 | [Block orientation](specs/orientation.json) |

Release 102 matches the existing hg38/mm10 examples and their cytobands. On
human chr16q and mouse chr8, regions 51562–51564 run forward, reverse, then
forward. Release 116 groups that part of chr16q into two forward blocks. Its
regions 191828–191830 on human chr12 and mouse chr5 show a clear reversal
between two forward blocks. The latter example requires GenomeSpy with built-in
mm39 support.

## Run

From the repository root with uv and Python 3.12 or newer, run

```sh
uv run --script recipes/ensembl-human-mouse-synteny/scripts/prepare.py
```

The first run downloads about 260 MiB of compressed tables. Subsequent runs
reuse the verified inputs. [The provenance record](provenance.json) pins both
analyses and the SHA-256 digests of the inputs and outputs.

For each release the script checks the method, species set and assemblies,
selects the matching `synteny_region` rows, pairs the `dnafrag_region` intervals
by ID and resolves chromosomes against `dnafrag`. It retains reference nuclear
chromosomes. One GRCm39 region lands on a scaffold outside the built-in
assembly. Each comparison uses its own original coordinates.

## Outputs and interpretation

`output/synteny-hg38-mm10.bedpe` and `output/synteny-hg38-mm39.bedpe` are
headerless, ten-column [BEDPE](https://bedtools.readthedocs.io/en/latest/content/general-usage.html#bedpe-format)
files. The first interval is human (hg38). The second is mouse (mm10 or mm39,
as indicated by the filename). Rows follow human chromosome order and
increasing human position.

| Columns | Meaning |
| --- | --- |
| `chrom1 start1 end1` | Human interval |
| `chrom2 start2 end2` | Mouse interval |
| `name` | Ensembl `synteny_region_id` within the source release |
| `score` | `.` because Compara provides no block score |
| `strand1 strand2` | Human and mouse strands, each `+` or `-` |

[Ensembl coordinates](https://jun2026.archive.ensembl.org/info/docs/api/general_instructions.html)
are one-based and inclusive. Each interval becomes zero-based and half-open by
subtracting one from its start. Both intervals have increasing bounds.

The specs load the files with `"format": { "type": "bedpe" }`. Equal strands
indicate forward orientation. When the strands differ, the specs pair
`start1` with `end2` and `end1` with `start2` to draw a reversed block.

Blocks can span gaps and local rearrangements. Mouse intervals can overlap,
including the two rightmost blocks in the chr16q/chr8 example. A segment shows
regional order and orientation. It cannot map individual coordinates between
species.

## Validation and rights

The script checks source identities, paired regions, chromosome bounds, strands
and final output fingerprints. The accepted extracts were also checked against
GenomeSpy's chromosome lengths and rendered with its SVG exporter.

Credit Ensembl Compara, the applicable release and [Dyer et al., Ensembl 2025](https://doi.org/10.1093/nar/gkae1071).
[The rights review](RIGHTS.md) covers the two extracts. The proposed release
root is `https://data.genomespy.app/datasets/ensembl-human-mouse-synteny/v1/`.
The repository's CC0 dedication does not apply to the data.
