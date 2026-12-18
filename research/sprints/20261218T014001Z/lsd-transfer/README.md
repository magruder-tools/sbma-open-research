# Does a separate muscle LSD1 experiment explain the nominal SBMA treatment shift?

**X08c–i · AI-assisted, preliminary analysis of mouse RNA · 18 December 2026 UTC**  
[Methods and replay](methods.md) · [Reference audit](../lsd-control/) · [SBMA sample concerns](../muscle/M05.md) · [Functional results](../function/)

**A positive match survives several routine checks and fails a stronger test of specificity.** A panel learned from six mice with or without muscle LSD1 deletion shifts in the expected direction in the SBMA experiment. Acute muscle injury shifts the panel four to five times as much. Including measured responses to disease and injury leaves very little extra predictive value for the knockout pattern. A check of the independent reference labels even changes the sign of the initial comparison.

The question matters because [Prakasam et al., Fig. 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig7) describes widespread RNA recovery under joint targeting of LSD1 and PRMT6 in AR100Q mice. Here we set aside the disputed WT reference entirely. We use the three libraries labeled AR100Q saline (D) and five labeled treated (T). Their identity is also uncertain. All treatment results below are **conditional on the labels**. The independent experiment removes one protein in another setting. Even a perfect comparison could miss an effect requiring the other target, a particular disease stage or a different degree of depletion.

## X08c and X08i · The direction depends on a source check

**04:38 forecast, 04:43 result.** I expected little agreement after removing genes that change early in AR100Q disease. In [Cai et al.](https://doi.org/10.1038/s41467-024-47846-9) select the 100 strongest increases and 100 strongest decreases after muscle LSD1 deletion, ranked by the Wald statistic. Exclude Kdm1a itself, low counts, ambiguous mappings and genes changing at least 1.3-fold in either direction in a separate two-month disease comparison. In each library subtract the mean log₂ level of the second set from that of the first.

| Reference interpretation | T minus D, log₂ | Fold change in panel ratio | As extreme in either direction, of 56 |
|---|---:|---:|---:|
| Three controls and three knockouts, primary | **+0.376** | 1.30 | 3 |
| Four controls and two knockouts using GEO description fields | **−0.248** | 0.84 | 2 |

**05:05 post hoc label challenge.** The [published supplemental R1 figure and raw read checks](../lsd-control/) favor three versus three. Using the GEO descriptions for the six available columns would select a different panel and point in the opposite direction. An extreme rank under relabeling alone offers little protection against this error. We did not treat either ordering as proof of the biological identity of any SBMA sample.

The positive result challenges the initial expectation. But just 47 of the 100 predicted increases rose and 78 of 100 predicted decreases fell. The two sets averaged −0.136 and −0.512 log₂ units. The rank correlation across all 7,448 eligible genes was 0.094. Changing the log offset, ranking 50 or 200 genes per side or using total-count scaling retained a positive score. [All 30 settings](results/panels.csv) · [Original 200 genes and derived differences](results/genes.csv)

## X08d and X08e · Which other conditions move the same panel?

**04:43 forecast, 04:45–04:46 results.** After the initial match I predicted at least one other wasting or injury comparison would equal or exceed it. A per-million scale with a common offset allows the same calculation in studies with different expression units. Mapping and effective detection limits still differ. These comparisons include **198 of the 200 genes** except for fasting, which includes 196.

| Study | Within-study difference | Log₂ change |
|---|---|---:|
| [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) | Nominal T versus D | +0.302 |
| [GSE313229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313229) | Muscle injury day 5, two diets | +1.459, +1.414 |
| [GSE261089](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261089) | Muscle injury days 4, 7, 14 | +1.507, +1.439, +0.649 |
| [GSE136627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627) | Denervation day 14 | +0.037 |
| [SRP196460](https://www.ncbi.nlm.nih.gov/sra/?term=SRP196460) | Denervation day 90 | +0.553 |
| [GSE272083](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272083) | Fasting versus control | −1.020 |
| [GSE202787](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202787) | Corticosterone, males and females | −0.477, +0.070 |

[All 36 comparisons and six panels](results/external.csv). Several share animals or controls. The same context problem affects [markers commonly used to infer denervation](../muscle/M09bc.md).

**Could direct binding help?** We checked proximity to binding by LSD1 or its partner, the glucocorticoid receptor (GR), in mouse muscle. Among 1,986 genes near both and passing the disease filter the rank correlation is 0.166. Much of that signal disappears when also excluding genes changing at least 1.5-fold after day-5 injury on either diet or day-14 surgical denervation. Among the 463 remaining genes near both factors the correlation is 0.031. A binding site within 2 kb of a gene start is only a proxy. This test will miss many distant enhancers.

Without any disease or injury filter, 12,259 genes yield a signed top-200 panel difference of +1.594. Both filters leave 1,570 candidates. Their new panel still separates every T from every D at +0.153, with 2/56 assignments as extreme. An independent day-4 injury comparison gives +0.185 and day 7 gives +0.378. These are exploratory filters applied after seeing the first results. [All eligible subsets](results/strata.csv)

## X08f and X08g · How much unique information is left?

**04:46–04:49 forecasts, 04:47 and 04:59 results.** Predict the T-minus-D change of each gene from measurements outside GSE193539. Learn coefficients on odd chromosomes and predict even ones, then reverse. Separately, score each of the eight libraries on the part of the knockout response left after accounting for the same predictors. The last column expresses the difference in **units of the measured knockout pattern**. It has no interpretation as percent target inhibition.

| Predictors before adding knockout | Held-out R² | Added R² from knockout | Pattern units, conditional 95% interval |
|---|---:|---:|---:|
| Reference abundance and gene length | 0.10324 | +0.004654 | +0.175 [0.086, 0.240] |
| Also two-month AR100Q disease | 0.56830 | +0.001327 | +0.081 [−0.017, 0.144] |
| Also injury and denervation | 0.61378 | +0.000816 | +0.064 [−0.009, 0.110] |
| Also 11-week AR100Q disease | **0.68912** | **+0.000048** | **+0.016 [−0.069, 0.067]** |
| Also a second 11-week comparison | 0.69025 | +0.000007 | +0.006 [−0.068, 0.053] |

R² refers to differences **between genes**. The intervals instead enumerate assignments of **eight libraries** under exchangeability and one additive shift. These are strong, unverified assumptions. There were 32/56 assignments at least as extreme as +0.016. Nearby LSD1 peaks gave slightly worse held-out prediction when adding the reference. Using ranks changed the coefficient sign. In a fasting comparison, adding the same knockout pattern improved R² by 0.0325 with a negative coefficient. Screening many outcomes helped find this illustration. [Prediction results](results/projected.csv) · [Library scores](results/coefficients.csv) · [Inversion and simulations](results/conditional.csv)

**Could the adjustment erase the signal we wanted?** The seven predictors removed just 6.8% of the variance of the **measured** reference. In a simulation, adding one quarter of exactly that pattern to any five of the eight log profiles passed a two-sided 5% assignment test in 56/56 allocations. Then we learned the pattern in two control and two knockout mice, adding a quarter of the change seen in the withheld pair. Eight of nine overlapping splits gave 56/56, one only 25/56. Removing the observed group difference before adding the simulated shift improved that split to 56/56. These are technical recoverability checks. Shared disease pathways, noisy deletion effects and nonadditive biology could still make the actual effect invisible.

## X08h · Two different ways to challenge the adjustment

**05:00 forecast, 05:01 results.** Each reference library classified on the expected side of the midpoint when removed before training, with one control scoring 0.459 on a scale from 0 to 1. Reselecting genes and normalizing entirely within the four training mice of each two-pair split preserved the planted quarter-scale counts above. The observed whole-profile coefficients ranged from −0.073 to +0.064. [Withheld libraries](results/holdouts.csv) · [Stricter split test](results/disjoint.csv)

Match each selected gene to five unselected ones of similar abundance, length, early and late disease response, injury response under two diets and denervation response. Restricting to complete autosomal features changes the panel difference to +0.421, of which the neighbors reproduce +0.363. The remaining +0.058 has 20/56 assignments as extreme. Correcting measured imbalance by linear regression gives +0.018. Some matches are poor. With new training pairs and reranked panels the corrected score ranges from −0.160 to +0.150. Two positive splits reach 2/56 and one negative split reaches 3/56. These overlapping analyses cannot be counted as independent confirmations. [Matching diagnostics](results/neighbors.csv)

## Decision and uncertainty

For investigators choosing a muscle RNA readout, use a stage-matched intervention comparison with independently verified identities, a disease control, a regeneration control and separate target measurements. Check the two targets separately as well as jointly. The strongest objection to this analysis is that a real therapeutic effect could operate **through** exactly the disease and injury pathways removed in the tests. A verified effect confined to those pathways would leave these residual scores small. The direct next check is matched target protein and RNA from the same labeled muscles, with independent muscle pathology. These results do not settle efficacy or justify changing treatment.

**Current impact out of 10.** X08c 3 for the initial match, X08d 5 for the counterexample, X08e 4 for choosing binding filters, X08f 5 for selecting disease controls, X08g 5 for calibration, X08h 4 for robustness and X08i 5 for auditing reference labels. High confidence in the measured sign reversal and injury counterexample, moderate in the choice of control panel, low in biological specificity. **Potential 7/10** if independently verified, stage-matched samples show which response tracks the individual targets and changes SBMA target selection.
