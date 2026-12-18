# T17 · Quality-of-life ratings around two leuprorelin start dates

AI-assisted, preliminary SBMA analysis, 18 December 2026 UTC. [Methods and audit](METHODS.md) · [Safety and alternative explanations](CHECKS.md)

**In one Japanese trial, the group starting leuprorelin reported more worsening on a five-item questionnaire in each of two 24-week periods.** The second comparison occurred when the former placebo group switched to active drug. Some of that difference came from improvement among those continuing treatment. Another blinded trial showed a smaller, uncertain difference. These data motivate checking when patients experience changes around treatment initiation. They cannot establish treatment-related harm.

## The two comparisons

The Japanese ALSAQ-5 is a questionnaire derived from an ALS instrument. Higher totals mean worse reported quality of life. The blinded JASMITT-06DB trial lasted 48 weeks. All 196 completers entered 07OP and received a further 96 weeks of leuprorelin. Call the original active group A and the original placebo group P.

| Change in ALSAQ-5 | Newly starting | Other group | Newly starting minus other |
|---|---:|---:|---:|
| 06DB weeks 0–24 | A +0.77 | P −0.09 | +0.86, nominal 95% CI +0.05 to +1.67 |
| 07OP weeks 48–72 | P +0.39 | A −0.52 to −0.38 | +0.77 to +0.90 **sample bounds** |
| Separate 11DB weeks 0–24 | Active +1.22 | Placebo +1.02 | +0.20, nominal 95% CI −0.86 to +1.26 |

The two 06DB/07OP rows reuse participants. Their signs are informative about timing, but they cannot count as two independent replications. Extra digits in these rows use sums compatible with rounded statistics in [K107, pp. 134–135](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=43). The 11DB comparison comes from [K106, p. 72](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=36). The observed differences are less than one point on a group mean. I have no established threshold for a meaningful change in SBMA.

### What survives simpler checks?

**The switch-period sign survives rounding and attrition.** In P the published mean score rose from 10.9 to 11.3, with all 98 entrants observed. In A it fell from 11.1 in 98 people to 10.6 in 97. Even if the one missing person had the highest reported week-48 score of 21, the other 97 started at a mean of at least 10.94. The raw score rows alone constrain P minus A change to roughly **+0.60 to +1.16**. These are limits on the observed means. An illustrative 95% interval for the crude contrast at correlation 0.50 between serial changes is −0.03 to +1.70. The required covariance is unpublished.

**A fixed starting imbalance alone cannot create the entire timing pattern.** Compare the same men at 24 and 72 weeks, reversing the sign of the group comparison at 72 and averaging the two. The original baseline cancels. Raw score ranges alone put this contrast between +0.245 and +0.766 points. Also, among the same 97 and 98 men, the P-minus-A difference in changes was larger during weeks 48–72 than during the preceding 24 weeks. That comparison removes a constant difference in rates. Its sampling uncertainty is large, and the sign need not persist when requiring all four visits through week 96.

**The independent challenge weakens confidence.** Adjustment for the baseline questionnaire score reduces the 06DB week-24 estimate from +0.86 to +0.66 [−0.07, +1.40]. In 11DB the analogous adjusted estimate is +0.19 [−0.82, +1.20]. An exploratory inverse-variance average is +0.49 [−0.10, +1.09]. The cohorts differ. Neither the first two estimates nor their average establishes a causal quality-of-life effect.

## Adverse events put the hypothesis in perspective

The [2017 review, pp. 16–17](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=18) already addressed modest differences in function and quality of life, possible effects of androgen suppression on muscle and the limitations of follow-up. The new question concerns the timing around first exposure.

Two safety tables start their clocks at first active dosing. Under their stated pooling rules, subtraction identifies six of 98 people with reported decreased libido in the first 84 days after switching, alongside eight among 142 initially active and none among 141 placebo recipients in the two blinded studies. The totals count people with coded events. These reports could affect patient experience or blinding. They do not establish a connection to the questionnaire. The forecast that hot flushes would be more frequent after switching than during continued treatment was unsupported.

Even removing any four of the original active participants, the number reporting decreased libido in 06DB, leaves the initial mean change at least 0.47 points higher than in placebo under the compatible-sum analysis. That check fails to settle the question in the switch group or 11DB. Broader groups of symptoms, unreported symptoms, clinic effects, expectation, prior treatment and chance remain plausible.

At 144 weeks a five-item muscle performance score favored continuous treatment in change from baseline, while ALSAQ-5 moved in the other direction and ALSFRS-R differed little. As [the sensitivity checks](CHECKS.md) show, clinical interpretation depends on scoring, missing outcomes, prior imbalance and which measures were examined.

## A test worth doing

Ask for aggregate paired ALSAQ-5 item and total changes, SDs and missing counts over weeks 0–24, 24–48, 48–72 and 72–96. Check whether reported problems and objective performance diverge when therapy starts, and whether the difference persists after identical baseline adjustment in a separate cohort. Record assessment timing, prior treatment, blinding and broad symptom categories. Use privacy-preserving summaries. An effect confined to a single visit type would favor a measurement explanation. A sustained effect with accompanying performance loss in an independent blinded cohort would raise a more substantive concern.

**Current research value 4/10, potential 7/10.** High confidence in the observed direction of the short-window contrast under the reported definitions. Low confidence in the mechanism or its generalizability. No clinical treatment advice follows.
