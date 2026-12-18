# T18 · A change in visit schedule predicted a testosterone dip in a second SBMA trial

**18 December 2026 UTC · AI-assisted, preliminary · Prediction partly supported.** In two Japanese trials, testosterone in the placebo arms fell **16–22% below the starting mean** at each reported follow-up without planned inpatient tests. It returned to within 2% of baseline at every reported follow-up with those tests. The most informative visit was week 24. The first trial included inpatient assessments then. The second kept swallowing and functional assessments but dropped the inpatient requirement. The dip moved to that visit.

![Mean testosterone changes in two placebo groups. The first fell at weeks 12 and 36 and returned near baseline at 24 and 48. The second fell at 24, then returned near baseline at 48.](placebo.svg)

The earlier trial report already describes temporary decreases at weeks 12 and 36. After seeing those means I checked the later protocol, predicted a week-24 dip of more than 0.5 ng/mL, then read the later hormone results. **The dip was 1.175 ng/mL.** The second prediction, about weeks 12 and 36, remains untested. The schedule and methods describe hormone collection then, but the later table and figure omit those summaries.

## The same week under different protocols

In [the side-by-side eligibility table](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=31), criterion 7 underlines **week 24** as the difference in when participants needed to be able to undergo inpatient assessment. The earlier [06DB schedule](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=34) lists inpatient serum creatine kinase and skin biopsy at weeks 0, 24 and 48. The [11DB schedule](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=21) lists them at 0 and 48. Both studies centrally measured serum testosterone and specified blood collection before dosing through week 36.

| Placebo group | Week 0 | Week 12 | Week 24 | Week 36 | Week 48 |
|---|---:|---:|---:|---:|---:|
| 06DB, 98–99 measured | 7.672 | 6.018 | 7.699 | 6.149 | 7.623 |
| 11DB, 42 without prior LH-RH agonist use | 7.86 | — | 6.61 | — | 7.71 |

All concentrations are in ng/mL. The [06DB](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=52) and [11DB](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=44) tables also give paired changes, which drive the calculations below. A dip is the average of the neighboring changes minus the intervening change. Week-24 comparisons use weeks 0 and 48 in both trials.

| Dip or contrast | Estimate | Conservative nominal 95% interval |
|---|---:|---:|
| 06DB week 12 | +1.668 | +1.269 to +2.066 |
| 06DB week 36 | +1.509 | +0.849 to +2.196 |
| 06DB week 24 | −0.049 | −0.463 to +0.357 |
| 11DB week 24 | +1.175 | +0.398 to +1.952 |
| **Week 24, 11DB minus 06DB** | **+1.224** | **+0.328 to +2.128** |

These intervals allow arbitrary correlations between visits, reported rounding and losses down to the smallest possible common set. They assume independent participants and approximate t sampling. They cannot account for shared site effects or exploration across the dossier. Doubling the sampling variance erases conventional significance for the cross-trial contrast. All three dips themselves remain positive at that inflation.

**The change affected many people.** The upper quartile of change was negative at all three dips. Conventional sample quartiles imply at least 48 of 99 in 06DB were below their own baseline at both weeks 12 and 36. At least 49 of 99 rose from week 12 to week 24, including at least 24 who rose by over 0.8 ng/mL. These are lower bounds from aggregate reports.

## Why the distinction matters

Between weeks 12 and 24 of 06DB, the treated group's mean rose by 0.095 ng/mL. The placebo mean rose by 1.681. **The active-minus-placebo difference therefore became 1.586 ng/mL more negative even though treated concentrations rose.** The same arithmetic direction held from 36 to 48 and in 11DB from 24 to 48. The treated changes by themselves have wide intervals and are sensitive to high observations. This gives a reason to report absolute concentrations, both arms’ changes and the arm difference together. It does not show a loss or gain of clinical benefit.

## What could explain it?

- **Collection context is plausible.** In non-SBMA studies, afternoon sampling and some meal challenges lowered testosterone by similar amounts. A paired clinical comparison found little fasting difference. We could verify neither clock time nor food status in JASMITT. Scheduling, recent exertion, sleep, processing, assay batches and anticipation of a procedure remain linked possibilities. The inpatient eligibility rule cannot prove when or where the blood was drawn.
- **A smooth annual rhythm fits poorly.** A calculation that cancels linear drift and any single annual sine wave at the nominal 06DB dates leaves a large residual. Actual date shifts, a roughly half-year cycle or more complex patterns remain possible.
- **A fasting protocol alone is insufficient reassurance.** The [NIH dutasteride trial](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#T2) reported overnight fasting. Placebo mean total testosterone still fell from 627 to 497 ng/dL at 12 months before reaching 542 at 24 months. The laboratory and assay changed after baseline. The small sample leaves considerable uncertainty.
- **The functional findings do not track this pattern.** The larger [11DB decline in ALSFRS-R](../T04/README.md) persisted at 48 weeks when placebo testosterone was near baseline. In [the extension](../T11/README.md) the switch group declined from week 72 to 96 with mean testosterone already low at both visits. There is no demonstrated link between the hormone dip and function.

**Next decision.** For longitudinal SBMA studies using testosterone, align blood collection across visit types and retain collection time, meal interval, actual visit setting, recent activity, dose timing and assay batch. Ask first for the two missing placebo summaries in 11DB and site-stratified paired changes by collection conditions. A persistent dip within matched collection conditions would weaken the simple timing explanation. Paired, blinded remeasurement in a common batch would separate some assay effects. This is a measurement question and gives no basis for changing treatment.

**Impact 5/10** for interpreting hormone trajectories and planning biomarker collection. High confidence in the printed pattern, moderate in the schedule association across two trials and low in any particular cause. **Potential 7/10** if actual collection data and an independent, controlled comparison establish a correctable bias of this size in SBMA.

[Methods, sources, checks and failed predictions](METHODS.md) · [Contrasts](midpoint.csv) · [Reproduction](run.py)
