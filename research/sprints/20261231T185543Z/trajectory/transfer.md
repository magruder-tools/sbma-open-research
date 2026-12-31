# The human signature changes direction between studies

**31 December 2026.** [Analysis plan](transfer-plan.md) · [Numerical results](results/transfer_groups.csv) · [File interpretation](preprint.md) · [Sample key](labels.md)

Of the 209 genes present at both day 21 and treated day 28 in the [Devine preprint release](https://doi.org/10.1101/2025.09.17.674754), 170 map by stable ID to the [common older human gene list](../glia/joint-plan.md). Of those, 140 met the expression criterion set in those two studies. We kept the direction in the day-28 file throughout. The preprint text, recovered **after** the first calculations, supports SBMA relative to control as the intended direction.

**In the Onodera data, 111 of those 140 genes point the opposite way.** In the Ogura data, only 71 of 140 point the opposite way. The former is a strong pattern within those cultures. It is not a portable disease marker.

## How much separation is there?

For each prior library, take the average logged expression of the 112 genes higher in the Devine table and subtract the corresponding average for the 28 lower ones. Compare the resulting score in SBMA and control donor groups. Zero means no difference in this relative balance. A positive difference follows the printed pattern. A negative difference reverses it. All differences below are in log₂ units.

| Prior cultures | Condition A | Condition B | Donor mean contrast | After any one donor omission |
|---|---:|---:|---:|---:|
| [Ogura](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138053), 3 versus 2 recorded groups | DHT +0.026 | Vehicle −0.284 | −0.129 | −0.332 to +0.075 |
| [Onodera](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142612), 4 versus 3 | NT −0.441 | P4 −0.487 | **−0.464** | −0.550 to −0.342 |

The Onodera contrast corresponds to a **27.5% lower** balance on the ratio scale. Both sides contribute. Genes higher in the released day-28 comparison average −0.199 log₂ units in Onodera, while genes lower there average +0.265. The rank correlation between signed effects is −0.491 in Onodera and −0.051 in Ogura. [Effect counts and medians](results/transfer_arms.csv)

Onodera has the most negative score of the 35 ways of labeling four out of the seven donor groups as cases. Two of the 35 are as extreme in absolute value. In Ogura, seven of ten are as extreme in absolute value. Looking for a large **common** difference in either direction in both studies gives 84 of 350 allocations at least as strong. Using all four arms gives 115 of 350. The actual four do not agree in sign. This is descriptive calibration with a selected set of genes. It is not randomized inference, and the two arms in each laboratory repeat the donor labels.

- Requiring an adjusted p-value below 0.05 at both Devine stages leaves 127 eligible genes. Contrasts remain −0.113 and −0.465. Keeping all 170 matched IDs gives −0.107 and −0.428. Same-symbol filtering, readout alternatives and related-control sensitivity appear in the [full results](results/transfer_groups.csv).
- CALCB illustrates the difficulty. Its two earlier SBMA/control log₂ differences average −0.273 in Ogura and +1.787 in Onodera. The Devine day-28T coefficient is −3.827. Absolute levels, treatment, differentiation and cell enrichment differ between studies. A single neuronal peptide measure cannot be assumed to have a universal disease direction.
- One potential explanation is maturation. The 112 positive genes include SOX2 and HES1 and have lower median neuronal enrichment in the independent adult spinal reference than the 28 negative genes. Adult spinal nuclei are an imperfect model of developing cultures. The [next checks](pathway-plan.md) test this without assigning cell identities from these scores.

## Reproduction

Build the two prior datasets and common cache under [glia](../glia/README.md). From this directory run `python3 transfer.py INPUT CACHE REPLAY`, using the original E-MTAB files for INPUT and the common human cache for CACHE. The [script](transfer.py) transfers unique stable identifiers. It averages the repeated related control labels on the logged scale, then gives each recorded donor group equal weight. Expression is log₂(TPM + 0.5) for Ogura and log₂(released quantity + 1) for Onodera. A common sample shift cancels because the two signed groups have equal total weight. Each donor stays together under all allocations. We calculate the larger of the two directional minima across studies, and separately across all arms. Opposite directions give a negative score. The corresponding upper tail includes the recorded labels.

[Mapping](results/transfer_coverage.csv) · [Gene properties](results/transfer_features.csv) · [Per-gene estimates](results/transfer_genes.csv) · [Joint allocation counts](results/transfer_joint.csv). Additional stage and subset comparisons are exploratory and assume no independent replication across repeated developmental stages.
