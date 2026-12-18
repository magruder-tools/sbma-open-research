# P57e · ALDH3A1 is higher in three ALS muscle comparisons

AI-assisted, preliminary · 18 December 2026 UTC · [Plasma question](README.md) · [Rerun](human-method.md)

**A useful distinction for SBMA.** In three small ALS muscle biopsy series, ALDH3A1 RNA is higher than in comparison muscle. In one series it barely changes in multifocal motor neuropathy (MMN), even though a muscle remodeling marker rises in both. Cultured myotubes give a different direction. One public dataset advertises an SBMA comparison but supplies only ALS and healthy samples. Look for the missing human contrast in existing muscle banks before assuming a generic response to nerve loss or an ALS-specific blood marker.

## Human muscle

At 15:21 we predicted higher expression in ALS biopsies, less evidence after culture. At 15:29 we added the linear transcript counts from a circular RNA study. At 15:32 we obtained these processed data results. ALS minus the listed comparator. Exact P is a two-sided enumeration of label assignments at the sample level, conditional on exchangeability. Array units are log₂ signal, RNA units log₂(counts per million + .5). Do not compare magnitudes across those scales.

| Source and material | ALS / comparator | ALDH3A1 | Exact P | ANKRD1 |
|---|---:|---:|---:|---:|
| [GSE41414](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41414), biopsy | 7 / 7 | +.342 | .0023 | +.819 |
| Same, deltoid only | 4 / 7 | +.431 | .0121 | +.803 |
| [GSE26276](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26276), biopsy | 3 / 3 | +.472 | .200 | +2.523 |
| Same, ALS versus MMN | 3 / 3 | +.441 | .300 | +.376 |
| [GSE215364](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215364), biopsy RNA | 5 / 5 | +2.186 | .0079 | +5.077 |
| [GSE122261](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122261), cultured myotubes | 6 / 6 | −.257 | .169 | +.560 |

All three biopsy directions persist after removing any one sample. In GSE26276 the MMN minus control changes were only +.031 for ALDH3A1 versus +2.147 for ANKRD1. The three-person groups cannot resolve specificity. ANKRD1 registers several forms of muscle stress. The cultured cells come from a separate study and undergo a different sequence of differentiation and sampling. This comparison cannot identify an effect of culture itself.

### Why the RNA estimate changes from 4.6-fold to nearly 28-fold

At 15:34 we inspected [Supplementary File 2, row 3401, columns B–H and Q](https://pmc-oa-opendata.s3.amazonaws.com/PMC9831722.1/aging-14-204450-s002.xlsx). The authors report +4.7951 log₂ fold change, SE .92165, adjusted P 1.35×10⁻⁵. At 15:37 an independent software implementation run on the same source counts gave +4.79508, SE .92164 and adjusted P 1.36×10⁻⁵. Across 35,978 matched reported rows, the Spearman correlation of effect estimates was .99999997. These are checks within the same ten samples.

- The ratio of mean counts after median-ratio normalization gives +4.790 log₂. The ratio of medians gives +4.253. One biopsy contributes **67%** of normalized ALS counts. The smallest log ratio after a single deletion is +3.508, about 11.4-fold.
- The unmodified mean log₂ CPM difference is +4.719. Adding .5 CPM before taking logs reduces it to +2.186. The control arithmetic mean is only .116 CPM. The offset overwhelms much of that signal.
- All 25 cross-group comparisons strictly favor higher ALDH3A1 in ALS on raw counts, CPM and median-ratio normalized counts. This is a finding in the observed samples only. A nominal permutation P=.00794 and a count-model adjusted P near .000014 answer different questions with different assumptions.

**15:40 sensitivity fit.** Adding reported age and sex to the negative binomial model gives +4.936, SE .917 and BH .00000404. Six residual degrees of freedom limit the adjustment.

The GEO ages average 60.4 versus 60.8 years. The groups have two versus four men. [Figure 1B](https://pmc.ncbi.nlm.nih.gov/articles/PMC9831722/#f1) shows both biceps and deltoid in each group. Under sex-restricted relabeling, the largest directional difference in 60 allowed assignments is the observed one (two times the smaller tail .0333). GSE41414 gives .00286 and its deltoid-only comparison .0267 under the same convention. All three [age comparison datasets](../muscle/M04.md) gave much smaller changes in log₂ CPM with the same .5 offset (−.093, +.204, −.071), with very low counts. The age checks do not exclude a disease interaction. Site, library batch, acquisition context, fiber composition, medication and selection remain possible explanations.

## The missing SBMA comparator

**15:21 expectation corrected at 15:22.** The GSE122261 title and Overall design describe 23 subjects including six with SBMA and five with adult-onset spinal muscular atrophy. The downloadable sample list, series matrix and all 12 files in the raw archive cover six ALS and six healthy samples. [Le Gall et al., mRNA gene expression profiling](https://pmc.ncbi.nlm.nih.gov/articles/PMC8978001/) correctly specifies six plus six. We could not locate a separate release of the other two groups. This discrepancy says nothing about whether they were assayed. The needed information is an accession or aggregate contrast for those two groups, if available.

**Judgment.** Data availability check 5/10 with high confidence. Tissue comparison 6/10 for investigators deciding which paired muscle, blood and electrophysiology measurements to request. Moderate confidence in the ALS RNA direction, low confidence in the mechanism. The 2026 [mouse study](https://doi.org/10.1016/j.freeradbiomed.2026.03.037) links Aldh3a1 to muscle-specific stress responses. These human transcript contrasts cannot establish the source of [circulating protein](README.md), measure treatment effects, or show a difference from SBMA. Potential 8/10 would require useful incremental discrimination in a new, matched symptomatic population, paired tissue evidence, and validation of the assay in SBMA.
