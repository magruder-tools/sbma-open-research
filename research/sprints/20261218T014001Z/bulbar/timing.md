# W05 | How much did severity and the timing of the swallow reading matter?

AI-assisted, preliminary · 18 December 2026 UTC · Human trial summaries · Exploratory

Two Japanese randomized SBMA trials gave different point estimates on a swallowing image. The **baseline difference was concentrated at the high end**. Putting both trials on a shared mix of baseline severity classes reduced the difference between their raw treatment contrasts from 3.80 to 1.32 percentage points. The result depends on the target mix, the bin definitions and imbalances between arms. It does not establish why the trials differed.

I also tested an idea about compensation. If repeat swallows mask changes in the ability to clear material, the apparent treatment difference might depend strongly on when the image is scored. The data do not give a clear timing effect.

## Baseline and change

F is pharyngeal barium residue after the first swallow. S is residue after completing a sequence within the same challenge. Both are scored percentages. A negative change means less material was scored as remaining. Several administrations of barium are a different comparison. I used unfiltered first-swallow results throughout. [W09](nesting.md) shows the risk of combining them with filtered follow-up analyses.

**W05c, 02:34:31 UTC.** The [Japanese assessment, G100 p. 26](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_G100_1.pdf#page=26) already discusses the lower baseline in JASMITT-11DB as a possible reason for the smaller treatment difference. After seeing that description I predicted the baseline F means **below 50%** would be within one percentage point. I expected common weighting to reduce the apparent difference in 06DB.

* [K100 Table 2.7.3.3-9, p. 35](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=54) gives the pretreatment F means. Among measured participants they averaged about 19.4% in 06DB and 11.96% in untreated 11DB.
* [K107 Table 2.7.6.3-4, p. 111](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=20) shows the baseline of the earlier double-blind study. Of 195 measured, 165 were below 50%. Combining the two arms in that subset gives 9.116–9.126%, allowing rounding.
* G100 p. 26 says **five** of 84 participants started at or above 50% in 11DB. The scan corrects an initial OCR reading of three. [K106 Tables 2.7.6.2-4 and -8, pp. 61 and 66](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=25) give baseline maxima of 75 and 65 across the arms. Among the 83 represented in treatment-end pairs the overall baseline maximum is 65. With identical nested readings, the sum in the high group is at least 75 + 65 + 3 × 50 and at most 75 + 4 × 65, before rounding. Subtract from the total and divide by 79. The remaining mean is **8.468–9.053%**. Without nesting, allowing five readings up to 75.05 takes the lower bound down to 7.962% and removes the one-point guarantee.

At 03:50:58 UTC I standardized the treatment-minus-placebo mean changes in F using the paired **unfiltered** strata of [K101 Table 2.7.3.3-17, p. 43](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=2). Classes were below 5%, 5 to below 20% and at least 20%. The target weights use the numbers in the classes across both arms. No 50% response group was reconstructed.

| Target weights | 06DB contrast (SE) | 11DB contrast (SE) |
|---|---:|---:|
| Original arm proportions, unadjusted | −5.26 | −1.46 |
| 06DB, 60 / 79 / 55 | −4.40 (2.50) | −3.44 (4.36) |
| 11DB, 26 / 44 / 13 | −3.95 (1.90) | −1.79 (2.78) |
| Both, 86 / 123 / 68 | −4.27 (2.29) | −2.95 (3.86) |

The weighted mean adds the three treatment contrasts times their weights. The illustrative variance adds squared weights times the two independent arm mean variances in each class. It treats weights as fixed. The small high-severity groups, especially in 11DB, limit precision. One of six exploratory normal intervals barely excludes zero. It uses 11DB weights on 06DB outcomes and should not be selected as an efficacy result. Even weighting 06DB to its own distribution moves its point estimate because treated and control participants started with different proportions. Severity within the broad classes, change-score coupling to baseline, eligibility, time since onset and altered ascertainment remain possible explanations. [K100 pp. 11–13](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=30) discusses eligibility differences. A participant without evidence of dysphagia on any of three screening assessments was excluded from 11DB.

## A test of the compensation idea

**02:07:52 UTC.** [Banno et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-tbl-0002) had a mean difference F − S of 6 points in SBMA and 0.5 in controls. G100 p. 26 explicitly raises compensation. I expected a baseline gap above 0.5 in each trial arm. Even giving each missing baseline reading any value from 0 to 100, the 06DB arm mean gaps would be at least 6.62 and 9.57 if all 199 had been measured. That bound needs both methods to target the same underlying assessments. It does not identify the difference for an individual.

**02:12:17 UTC.** I expected a bigger gap on a larger challenge and attenuation with averaging. Both predictions failed. The 84 pretreatment 11DB participants had a mean gap of 2.79 points on a single small administration, 2.97 across three and 2.55 at 10 mL. The direction held in each arm. [W07](challenge.md) follows up the competing information in the swallow count.

**W05b.** I expected a larger magnitude for the treatment contrast on the gap than for the contrast on S in 06DB. This failed too. I knew several previous effect estimates, so the checks were exploratory. At 02:19:24 UTC I predicted later-trial S changes around −1.32 and −0.90 from the pooled means before opening the breakdown. These matched [Hashizume et al., Table 4](https://link.springer.com/article/10.1007/s00415-019-09251-x/tables/4). That is an internal check.

| Treatment minus placebo change | F | S | F minus S | Lower SE bound for this subtraction |
|---|---:|---:|---:|---:|
| 06DB | −5.26 | −3.21 | −2.05 | 1.278 |
| 11DB previously untreated | −1.46 | −0.41 | −1.05 | 1.005 |
| Published pooled | −4.12 | −2.36 | −1.76 | 0.926 |

Differences of the published marginal effects need not equal changes in a common set of paired gaps. The SE column rounds down. Treatment end includes discontinuation. [K105 Tables 2.7.6.1-7 and -8, pp. 15–16](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=39) already notes that baseline adjustment weakened the S result. The present comparison uses unadjusted changes only. I used K105's 96 paired placebo F observations. The journal's Table 4 displays 98, inconsistent with the 138 pooled and 42 later observations in [Table 2](https://link.springer.com/article/10.1007/s00415-019-09251-x/tables/2) and Table 4. The 06DB active F interval in Table 4 is also off center. I used K105 SDs. I checked the PMDA scans and the publisher's tables directly.

### How low could the uncertainty go?

**02:25:23 UTC, post hoc sensitivity.** Use the usual empirical variances of the four means and independent randomized arms. Model the within-arm covariance by centering each observed change series, dividing by its Euclidean norm, inserting zeros for absent observations and taking the dot product ρ of these unit vectors. This gives the usual paired estimate for identical samples and a stated convention for incomplete data. With first and sequence standard errors a and c, the arm contributes (a − c)² + 2ac(1 − ρ) to the variance. For either trial separately even setting ρ to one does not produce a nominal two-sided |z| of 1.96.

Pooled results come closer. In 06DB placebo the most negative F change was −85, yet S went no lower than −20. Conversely S reached +45 while F went no higher than +48. Put these extrema in units of their own pooled SDs after subtracting the respective pooled placebo means. For the two extrema, any corresponding measurement is constrained by the **same trial's** limits. A missing companion contributes zero after centering. The absolute standardized differences are at least 2.741 and 1.821. If both extrema occurred together their opposite directions only increase the squared discrepancy.

Both pooled placebo series have n = 138. Their squared standardized distance is 2(n − 1)(1 − ρ), so ρ is at most 0.961. This pushes the smallest modeled pooled SE above 0.926 and the largest nominal |z| below **1.912**, allowing print rounding. For pooled and 11DB sequence results the script converts arm-specific 95% interval half-widths to SEs assuming ordinary t intervals. A separate average weighting the trial contrasts by paired F sample size gives |z| below 1.863 assuming independent trials. The participants may overlap slightly across trials. These calculations exclude neither a real difference nor narrower uncertainty under a different analysis.

**Current impact 4/10, potential 6/10.** Confidence is high for the arithmetic, moderate for case-mix comparability and low for true effect modification. Trial designers should plan the baseline target distribution and measure both stages in the same people. An independently repeated joint contrast with verified measurement timing and a patient anchor would be more informative than choosing a stage by its separate P value.

Run `python3 -B timing.py`. [Code with inputs](timing.py) · [Expected output](timing-results.txt)
