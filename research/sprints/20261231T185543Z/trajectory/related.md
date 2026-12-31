# A prediction in one additional SBMA background

[Question fixed before opening expression measurements](candidate-plan.md) · [GSE248085](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248085) · [Article](https://doi.org/10.1093/nar/gkae310) · [Inputs](maturation.tsv)

We predicted higher PRKG1 and lower ARHGEF4 in another human motor neuron preparation. **PRKG1 separates all four comparisons in the predicted direction. ARHGEF4 has a small difference in the predicted direction with two of four comparisons lower.** This experiment uses one parental background, two cultures in each condition, and a particular corrected line. The result cannot distinguish the disease repeat from other line differences. A [new consistency check](reconciliation-plan.md) arose from the published supplement. The numbers below use GEO counts and do not depend on that workbook.

| Test in SBMA vs corrected | Ratio | Comparisons higher out of four | Interpretation |
|---|---:|---:|---|
| PRKG1 | 1.462 | 4 | Direction reproduced within this comparison |
| ARHGEF4 | 0.978 | 2 | Direction only, little separation |
| KCNIP4 | 0.888 | 1 | Opposite to earlier positive prediction |
| NRXN3 | 2.224 | 4 | Large positive difference |
| KCNIP4 and NRXN3 mean on log scale | 1.405 | 4 | Fails the requirement that **both** rise |
| MID1 | 0.506 | 0 | Opposite to the original positive prediction |
| FAM135B | 0.545 | 0 | Lower, previously reported by the authors |
| CALCB | 5.127 | 4 | Strong signal here, opposite to the human day-28T file |
| AR | 1.477 | 4 | AR RNA itself differs across these lines |

[Target counts and effects](results/isogenic_targets.csv) · [Panels](results/isogenic_panels.csv) · [Quality checks](results/isogenic_qc.csv) · [Individual panel genes](results/isogenic_shared.csv)

The minimum PRKG1 separation is 1.276× under the primary calculation. Mean raw counts are 144.5 versus 102.5, or 2.44 versus 1.65 counts per million. Across five normalization and offset choices, ratios range from 1.293 to 1.468. In the separate SCA1 comparison, PRKG1 is 0.875× with two of four differences positive. SCA1 involves another cell line and disease. It does not establish SBMA specificity. Four sample pairs reuse just four observations. With two samples per group there are only six possible group assignments.

The [human day 21 and d28T signature](transfer.md) gives a ratio of 0.774 for 136 of 140 genes, with every comparison negative. The smaller cross-species panel gives 0.953 for 65 of 66 and also has four negative comparisons. The latter includes 38 individual genes with the expected sign and 26 with the opposite sign. Magnitudes and the weighting of each side matter. The single-gene result does not rehabilitate either panel.

## Why the six-marker mean is misleading here

The geometric mean of six motor neuron markers rises 2.15×. On inspection, MNX1, ISL1 and ISL2 rise 2.69×, 3.39× and 11.06×. CHAT, SLC18A3 and SLC5A7 are 0.98×, 1.12× and 0.89×. The corresponding three-gene means are **4.66× and 0.99×**. This split was made after seeing the six results. The first group includes developmental transcription factors and the second reflects cholinergic machinery. Neither identifies the number of motor neurons in a mixed sample. The five neuronal markers together are 0.96× and three progenitor markers 0.82×. Changes in developmental state or cellular composition could contribute. The planned [healthy reference series](development-plan.md) offer a way to check.

## A separate archive with overlapping lines

[GSE140015](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE140015) has 11 files and 50 ENA runs. Four titles agree exactly with the expression filenames, and five agree at group level. Six group assignments differ. The columns do not provide an independent sample name. Median-centered log counts or expression give different ratios depending on the key. Across 11 files, the sum of total gene reads correlates 0.977 with the corresponding ENA read totals when joined on the accession and title, versus 0.478 when the expression filename suffix is used to look up the corresponding title. The coefficient of variation of their ratio is 0.029 versus 0.131. Counts can overlap, and assignment of reads to features varies. These checks support consistency of a file with an accession. They cannot verify the biological group recorded for a library.

| Quantity | Use sample titles | Use expression filename suffixes |
|---|---:|---:|
| PRKG1 SBMA/control, TPM | 1.067 | 1.574 |
| PRKG1 SBMA/control, junction reads | 1.120 | 1.565 |
| ARHGEF4 SBMA/control, TPM | 0.666 | 0.797 |
| AR knockout/control, AR junction reads | 3.261 | 0.226 |
| AR knockout/control, FAM135B junction reads | 0.027 | 23.284 |

[Assignment](results/overlap_assignment.csv) · [All read classes](results/overlap_fields.csv) · [Group checks](results/overlap_groups.csv) · [Both keys](results/overlap_sensitivity.csv) · [Original report](https://doi.org/10.1172/jci.insight.136539)

An AR knockout label alone does not imply no RNA. We did not select an interpretation by agreement with any target. Of nine distinct line reference labels, five coincide with all five in the older [GSE138053](../glia/human.md) iPSC series. None of the 11 × 12 pairs exactly matches across the 60,448 genes for even one of eight read classes. The absence of identical files cannot establish independent subjects. **Do not count this series as independent replication.**

## Reproduction

Generate the older human caches as for [the transfer](transfer.md). Use the [manifest downloader](source.py) and the earlier [glia source list](../glia/sources.tsv). INPUT contains the E-MTAB downloads, HUMAN the earlier human input files, CACHE the processed older human data and NEW the additional GEO downloads.

```sh
python3 source.py NEW maturation
python3 related.py NEW INPUT CACHE REPLAY
python3 overlap.py NEW HUMAN CACHE REPLAY
```

[related.py](related.py) checks sample titles, treatment, accession links and internal column names. It uses 63,241 distinct identifiers and scales each four-sample comparison separately. The primary scale divides each library by the median ratio to the per-gene geometric mean among rows positive in all four samples. Factors are rescaled to product one. Take log₂ of one plus this value. Report two to the power of the difference of group means. Checks include three CPM offsets and a median-centered log scale. Single-gene and marker summaries use unique public labels including NALF1 for FAM155A where required. The signed panels use the common earlier annotation and require unambiguous matches. Panel output includes the numbers observed with positive counts in any sample and at least ten counts in every sample. A matched label with no counts is retained in the primary calculation. Ratios involving only one or two reads, including UTS2 and CALCA, are particularly unstable.

[overlap.py](overlap.py) uses the same set of group-plus-replicate names under each key, including the donor grouping appropriate to that key. Within each scenario, average logged measurements within recorded donor group and give each donor group equal weight. Use a 0.5 offset for TPM and 1 for counts, with median centering over the same 12,032 genes as the earlier joint comparison. The file-suffix scenario is hypothetical and assumes a complete name reassignment, including grouping metadata. No attempt was made to identify anyone.

**Reuse warning.** The [row-by-row reconciliation of Supplementary Table 1](supplement.md) finds different gene labels for all 336 negative effects, with the same overall set. The top ten genes by effect magnitude change entirely.
