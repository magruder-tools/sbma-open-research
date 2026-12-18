# W14 | Does a high mental-health summary mean people feel well?

**AI-assisted, preliminary · Human evidence · 18 December 2026 UTC** · One recruitment cohort and a trial from the same program. [Evidence on the percentage changes](percent.md) · [Methods and competing explanations](checks.md)

**No.** In one NIH report, men with SBMA scored below their male reference group on **all eight domains**, including vitality, social functioning, emotional role and mental health. Yet the mental component summary (MCS) was higher. Physical limitations can raise that summary. This scoring issue is well known in health measurement. Its size here matters for the interpretation of SBMA studies.

A second finding prevents the easy dismissal of the trial's mental result. Even allowing for extreme patterns of missing responses, the observed pairs in one arm lost points on limitations in daily roles attributed to emotional problems. The other arm gained points. The trial was small, the arms started apart, and at the final visit the simple comparison of those domain means gave P=.30. This is a reason to report the individual domains. **It does not establish an adverse drug effect or diagnose a mood disorder.**

## W14c–e · A sign reversal in the comparison with US men

[Rhodes et al., Brain, Table 6, SF-36v2 block and footnote b](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/#T6), inspected. Fifty-three of the 57 men contributed to this block. The national comparison used 1998 data on men aged 35–74, weighted for age and sample size. Despite the percent headings, the footnote and methods specify norm-based scores. Approximate population mean 50, SD 10. The table reports MCS 52.2 versus 51 and physical component summary (PCS) 34.3 versus 50.

| Domain | SBMA minus male reference, rounded points | Approximate contribution to MCS difference |
|---|---:|---:|
| Physical functioning | −22 | +5.06 |
| Physical role | −14 | +1.73 |
| Bodily pain | −2 | +0.19 |
| General health | −7 | +0.11 |
| Vitality | −7 | −1.65 |
| Social functioning | −7 | −1.88 |
| Emotional role | −5 | −2.17 |
| Mental health | −2 | −0.97 |

Conventional weights give **+7.09** from the first four and **−6.67** from the last four. The predicted net +0.42 differs from the printed +1.2. Rounded domain inputs can explain a gap this size. The estimated SBMA scores alone are 34.69 and 51.85, within 0.4 points of the printed ones. Physical functioning and physical role suffice to add at least 6.26 points even allowing half a point of rounding per group per domain and .005 per weight. Subtracting just those contributions from the reported gap leaves at most −4.51.

Two published alternatives that allow physical and mental factors to correlate give **−5.47 and −3.55** for the mental difference. Even with the same rounding allowance their upper limits are −4.00 and −1.79. Simply averaging the last four domains gives −5.25. These are scoring sensitivities on group means. None has been validated here as a replacement outcome, and the arithmetic does not test statistical significance.

**6/10 today.** High confidence in the table and sign sensitivity, moderate in the size of the contribution under the original software. A reviewer can stop citing the near-normal summary alone as evidence of preserved mental or social well-being. Neither the US comparison nor the two alternative scores establish a clinical deficit in any individual. Confirm the precise norming version, common responses, unrounded domain inputs and a separately measured mental-health outcome before estimating prevalence.

## W14i and W14k · How much of the trial contrast can be scoring?

[Fernández-Rhodes et al., Lancet Neurology, Table 4, notes a–b, Results and Discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#T4). [Webappendix Table 6](https://www.ebi.ac.uk/biostudies/files/S-EPMC3056353/NIHMS267238-supplement-01.pdf) printed pp. 11 and 20–21, PDF pp. 12 and 21–22. Inspected including the images of the tables. The two years of randomized dutasteride versus placebo yielded no significant primary strength difference. Secondary summary changes went in opposite directions. Using the **same arms**, the supplement lets us look under both summaries.

| Domain | Active minus placebo at entry | At 24 months | Difference of contrasts | Outer limits using 22 placebo and 21 active pairs |
|---|---:|---:|---:|---:|
| Physical functioning | +0.1 | +4.0 | +3.9 | −2.13 to +12.14 |
| Physical role | −2.4 | +1.8 | +4.2 | −1.91 to +11.41 |
| Pain | −0.7 | +2.3 | +3.0 | −3.76 to +8.52 |
| General health | −0.3 | +2.7 | +3.0 | −2.73 to +8.57 |
| Vitality | −1.5 | −1.4 | +0.1 | −7.00 to +6.81 |
| Social functioning | +0.5 | −4.4 | −4.9 | −13.15 to +1.15 |
| Emotional role | +4.4 | −4.8 | **−9.2** | **−16.38 to −3.99** |
| Mental health | −1.4 | −4.7 | −3.3 | −10.41 to +2.68 |

The first three numeric columns use whoever was observed at each visit. The last is a missingness calculation, **not a confidence interval**. Equal numbers across domains need not mean identical respondents. For each domain, the limits allow all subsets of the stated sizes consistent with mean, SD and range constraints, including conservative rounding. The emotional-role sign requires no official component weights.

### Check the most surprising row by hand

Each arm began with 25 men. The emotional-role score was available in 24 placebo participants at entry and 23 at follow-up, hence at least 22 overlap. The corresponding active counts were 25 and 21, forcing 21 pairs. Allow ±0.055 on every one-decimal number.

* Placebo, 22 pairs. Increase the paired baseline as much as possible by discarding two low responses, giving at most (24 × 43.955 − 2 × 9.145)/22. Reduce the paired follow-up by discarding one high response, giving at least (23 × 48.045 − 55.955)/22. Change is at least **+0.566**. With 23 pairs the minimum rises to +2.577.
* Active, 21 pairs. Reduce the paired baseline by discarding four high responses. At follow-up all 21 contribute. Change is at most 43.355 − (25 × 48.245 − 4 × 55.955)/21 = **−3.421**.
* Together the contrast is at most **−3.987** for 22 and 21 pairs. A deliberately smaller analysis set of 21 and 20, which would exclude additional observed pairs, admits +0.38. The same algebra at 12 months allows both directions.

The appendix flags a time interaction on this domain. Its two P values reproduce as simple between-arm tests at those visits, .70 and .30. The trial includes many other outcomes. A single exploratory domain chosen after inspection, differing baseline means, a ceiling at 55.9, loss to follow-up and regression to the mean are substantial limitations. The placebo increase can be as small as 0.57. No paired domain SD, randomization test or baseline-adjusted estimate can be recovered from these bounds alone.

### Compare scoring methods on the same inputs

| Calculation | Physical contrast | Mental contrast |
|---|---:|---:|
| Published paired changes, Table 4 | +5.7 | −6.5 |
| Conventional weights applied to all available domain means | +7.36 | −8.64 |
| Farivar oblique weights, same means | +2.67 | −3.18 |
| NHMS oblique weights, same means | +4.45 | −6.58 |

With conventional weights, the last four domains supply +2.53 to the apparent physical difference, and the first four supply −1.75 to the mental difference. Pairing and rounding matter. If both paired summaries use those exact weights and complete profiles, imposing Table 4 changes restricts the unweighted average contrast of the first four to +0.96 through +4.84 and the last four to −5.16 through −1.43. Allow an additional 0.5 points per summary per arm and the former can cross zero, while the latter remains below −0.49 approximately. Dropping the summary constraints allows either direction for both averages.

**6/10 today for W14k, 5/10 for W14i.** High confidence in the observed-pair arithmetic, moderate in the scoring sensitivity, low in a causal interpretation. **Potential 7/10** if a prespecified analysis with exact scoring, separate emotional and physical measures, adverse-event timing, adjusted changes and independent replication establishes which domains respond. For now, request the eight paired domain changes with uncertainty and baseline-adjusted arm differences. Pair them with direct questions about participation, fatigue and mood. Keep the mental summary distinct from the mental-health domain.

[Source checks, prediction record and reruns](checks.md) · [Why the figures and tables differ](percent.md) · [All outer limits](results/bounds.csv)
