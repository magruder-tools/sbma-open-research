# P57k.2–3 · The same muscle RNA pattern can accompany larger or wasting fibers

AI-assisted exploratory reanalysis · 18 December 2026 UTC · [UBR4 table check](README.md) · [ALS muscle sections](../spatial.md) · [Individual markers in SBMA](../mouse.md)

**For SBMA experiments, pair RNA with specific force, nerve supply and tissue composition.** Some of the same transcripts rise after an intervention that enlarges fibers and after injury or prolonged denervation. Bulk RNA alone cannot tell you which process dominates. These data make UBR4 a useful comparison. They provide no reason to inhibit UBR4 in patients.

**Impact 5/10 for interpreting mouse experiments.** High confidence in the table reconstruction, moderate in the shared response and low in any common mechanism. Potential 7/10 if an independent experiment can distinguish remodeling from loss of innervation and predict force after treatment, with muscle composition and achieved protein change held comparable.

## P57k.2 · Age, duration and extent of perturbation travel together

[Hunt et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7930053/), Figs 1–2, Supplementary Fig 2 and mouse methods, already show attenuation of many effects with aging. Larger muscles did not generate more absolute force. Force normalized for size fell. Both knockout and comparison groups received tamoxifen at three months. The two cross-sectional comparisons therefore also differ in time since induction and possibly in survival.

We checked all [GSE149637](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149637) group labels and the two sheets of the [supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC7930053.1/41467_2021_21738_MOESM2_ESM.xlsx). Reversing the order of four blocks of four mice, with order within blocks preserved, aligns all 14,470 RNA rows to GEO. The three pairs of fold changes and P values reproduce on the original TPM scale. All three protein fold changes reproduce across 4,375 entries. **There is no sign of the [earlier table alignment problem](README.md) in these comparisons.**

The question here is whether two knockout effects differ. The table gives the mean difference of log₂(TPM + 0.5) within each age and adjusted P for the **6-month minus 24-month difference of effects**. This differs from the paper's log of a ratio of means.

| RNA, sheet row | At 6 months | At 24 months | Interaction, equal variance BH | Interaction, unequal variance BH |
|---|---:|---:|---:|---:|
| Ubr4, 504 | −1.07 | −1.08 | .996 | .996 |
| Sln, 14385 | +3.64 | +.25 | .014 | .068 |
| Aldh3a1, 14352 | +1.78 | +.28 | .070 | .163 |
| Ankrd1, 12445 | +2.14 | −.47 | .014 | .068 |
| Myog, 13498 | +2.00 | −.46 | .024 | .076 |
| Eda2r, 505 | +1.29 | −.11 | .076 | .141 |

Each column of adjusted P uses all 14,470 tests. Balanced groups give identical standard errors, but the residual degrees of freedom differ. Replacing 12 with a Welch–Satterthwaite estimate reduces discoveries below .05 from **304 to 11**. Other scales give 236–304 versus 8–11. The signs of the last five interaction estimates survive leaving out any one observation. Four mice per cell cannot settle the variance model.

UBR4 protein log₂ change was −.845 in the younger comparison and −.440 in the older one. Similar RNA changes can mask a difference in the size of the protein perturbation. UCHL1 protein changed by +1.726 and +.098, respectively. Changes could reflect altered degradation or turnover, tissue composition, or stress. We have no demonstration that UCHL1 mediates the phenotype.

As a broad check, the two [2019 acute perturbations](methods.md) with the labeled triplets had Spearman correlations of .538 and .368 with the young knockout across 9,121 shared, expressed RNA genes after removing the named targets. The correlations with the older knockout were .123 and .028. The two acute estimates share controls. Related studies from one research group supply cross-experiment consistency, with no assurance of external generalization.

## P57k.3 · What else follows the pattern around Aldh3a1?

At 16:17 UTC we predicted stronger expression of positively associated genes in young Ubr4-deficient muscle, prolonged denervation and SBMA than in simple unloading. We knew individual markers and had previously studied these cohorts. This was a forecast of a new score in familiar data.

Start with [GSE271011](../spatial.md), five SOD1 mouse sections and 4,476 genes ranked by mean **within-neighborhood** correlation with Aldh3a1. Take each 5% tail. Remove the P57h panel of 83 including Aldh3a1 and the eight named 2019 transcripts from consideration. This leaves 207 high, 214 low and 3,994 middle genes before matching. For each available high or low gene, subtract the mean log expression of middle genes in the same abundance bin. Match simultaneously by mean SOD1 counts per million and pooled log expression in the target experiment, using eight quantiles of each. Average residuals within each animal and compare arms.

| Mouse comparison | High minus matched middle | Low minus matched middle |
|---|---:|---:|
| 2019 first vs control | +.167 | −.099 |
| 2019 second vs control, aligned | +.038 | −.033 |
| Young Ubr4 deletion | +.106 | −.083 |
| Old Ubr4 deletion | −.009 | −.012 |
| Old vs young WT, same study | +.146 | −.069 |
| Old vs young, separate spatial study | +.105 | −.034 |
| AR113Q vs WT, weeks 5 / 26 / 52 | +.042 / +.184 / +.236 | −.005 / −.190 / −.258 |
| Week 52 antisense vs mutant vehicle | −.059 | +.104 |
| BAC SBMA vs muscle rescue, weeks 15 / 26 | +.020 / +.089 | −.115 / −.246 |
| Denervation, day 21 TA / isolated EDL fibers | +.778 / +.612 | −.490 / −.488 |
| Injury, days 4 / 7 / 14 | +1.040 / +.715 / +.148 | −.941 / −.576 / −.119 |
| Unloading, day 7 | +.086 | −.020 |
| SCA1 / R6/2 | +.456 / +.281 | −.461 / −.360 |

**The counterexamples matter.** Aging alone shifts this measure, even when [Aldh3a1 remains scarce](../spatial.md). The second acute UBR4 group gives little signal once aligned (high side +.038, two-sided permutation P=.70). In the 2021 study the same high-side test gives .029 and .771 for young and old. These P values describe granularity under exchangeable assignments. They do not test the difference between ages. The whole SOD1 rank order correlates only .223, .049 and .089 with 2,396 uniquely matched protein changes in young knockout, old knockout and WT aging.

Across other cohorts, high-side changes after surgical denervation rose from +.144 at day 1 to +1.007 at day 90. Early injury produced equally large shifts. The negative tail often moves in the opposite direction, consistent with changing proportions of mature muscle and other components. This profile lacks diagnostic specificity. A useful future test would collect adjacent histology, innervation and force from the same muscle and estimate the scores separately within equivalent fiber types.

## Replay and scope

[Age analysis](age.py) · [Matching and permutation](neighborhood.py) · [Additional cohorts](transfers.py) · [Study and arm keys](../../muscle/METHODS.md) · [Injury and denervation inputs](../../muscle/M09bc-methods.md)

From this directory, first complete [P57k.1](methods.md) into `inputs` and [P57h](../spatial.md) in its parent. Copy the P57h raw inputs into the same `inputs` directory, leaving its ranking files in `../sections`. Build the earlier muscle cache with the M09b–c replay above. Set the last command's first argument to that cache. Use the listed Python packages for both analyses.

```bash
python age.py inputs ../sections results --fetch
python transfers.py ../../../cache results results
```

The first script tests seven contrasts including a deliberately shifted comparator. The second evaluates 48 more, including negative controls, two rankings, three bin choices per ranking and the high, low and difference scores. It also checks 37 marker names where available. Many share animals, controls, investigators or gene sets. Several contrasts use different log abundance scales, so avoid quantitative cross-study calibration. The marker list was assembled during exploration.

Use paired signs in SRP196460 and GSE313229, animal means for the two diaphragm regions, and unpaired permutations elsewhere as diagnostics only. Linkage is unclear in GSE217928. Withhold permutation results for GSE136627 and for the disputed [GSE193539](../../muscle/M05.md) treated comparison. No claim depends on a disputed arm. Several unpaired calculations would be inappropriate for formal inference if limbs or litters were linked. These screens omit across-screen error correction. Source data and individual-level observations are excluded.
