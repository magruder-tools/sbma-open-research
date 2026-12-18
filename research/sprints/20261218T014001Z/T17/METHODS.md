# T17 · Sources and statistical checks

[Summary](README.md) · [Alternatives and safety analysis](CHECKS.md)

## Reproduce

Run `python3 reproduce.py` in this folder, or call the script by path. Use Python 3.10+, NumPy and SciPy with `scipy.optimize.milp`. The script rebuilds all aggregate outputs and runs [independent arithmetic checks](verify.py). No participant records are used. Manual inputs are [sequence.csv](sequence.csv), [baseline.csv](baseline.csv), [challenge.csv](challenge.csv), [reports.csv](reports.csv) and [onsets.csv](onsets.csv). The readout in each source row may have independent rounding.

## Public Japanese sources

The K-series are sponsor summaries hosted by PMDA. A100 is the public review. I used OCR to find tables and checked the cited numerical rows visually on rendered pages. Printed page numbers and one-based PDF indices differ. [Source hashes](source_sha256.txt) identify the inspected files.

| Source | Printed page, PDF index and relevant content |
|---|---|
| [A100](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=18) | 16–17, PDF 18–19. Table 7 and surrounding discussion of ALSFRS-R, QMG, walking distance and ALSAQ-5. The table uses end of dosing including withdrawal. |
| [K100](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=35) | 16, PDF 35. Modified QMG, five selected neck and limb items, higher indicates worse function. Japanese ALSAQ-5, five selected ALSAQ-40 items, higher worse. |
| [K105](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=49) | 10–11, PDF 34–35, 06DB schedule and completion. Printed 25, PDF 49, Table 2.7.6.1-17, week-24 ALSAQ-5 changes and quartiles. 34, PDF 58, Table -24, adverse events. Printed 36, PDF 60 completes the injury rows. |
| [K106](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=36) | 72–75, PDF 36–39, Tables 2.7.6.2-12, -13, -15. The 11DB group without prior LH-RH agonist treatment, 未治療例. 84, PDF 48, Table -23, safety. |
| [K107](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=43) | 105–108, PDF 14–17, 07OP trial eligibility, schedule and disposition. 126–135, PDF 35–44, Tables 2.7.6.3-15 through -21, initial and final scores, changes, one- and two-sample tests. Printed 136, PDF 45, Table -22, testosterone. Printed 142–143, PDF 51–52, Table -26, treated-sequence cumulative events. |
| [K108](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K108_1.pdf#page=1) | 147, PDF 1, final rows of Table 2.7.6.3-26. Fall coding was unsuitable for a comparable early-window analysis. |
| [K102](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K102_1.pdf#page=9) | 13–15, PDF 9–11, Tables 2.7.4.1-4 and -5 and intervening text. Exposure periods, first-dose clock, gap exclusions, pooled coding. Printed 26, PDF 22, section 2.7.4.2.1.3 confirms early blinded rates. |
| [K103](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K103_1.pdf#page=47) | 106–107 and 110–111, PDF 47–48 and 51–52. Tables 2.7.4.7 Appendices 9 and 11. Adverse events by onset interval, coding with MedDRA/J v19.0. |

The [original randomized publication](https://pubmed.ncbi.nlm.nih.gov/20691641/) reports 204 randomized, 199 treated. The primary endpoint involved swallowing. The 196 people completing 06DB entered the extension, 98 from each arm. 07OP required completion of the 48-week evaluation, and the first extension dose followed that assessment. The calendar interval could vary. Active drug in both groups is independently consistent with mean serum testosterone in P dropping from 7.623 ng/mL at week 48 to 0.322 at week 60. This comparison does not show mediation.

## Definitions and calculations

A denotes the originally active group, P original placebo. The numbers 6 and 11 in output labels refer to 06DB and 11DB. QOL is ALSAQ-5, QMG the modified performance measure, FRS the Japanese ALSFRS-R, on which higher means better. Week always refers to the original study baseline. The first 24 weeks of 07OP are therefore weeks 48–72.

### Rounding

[transition.py](transition.py) checks reported integer change sums S and sums of squares Q using mean S/n, sample SD² = (Q − S²/n)/(n−1) and the necessary condition Q and S have the same parity. Allow half the last displayed unit of the mean and SD, and nearest rounding or truncation to three decimals for reported p-values. Apply two-sided one-sample tests using S/(√n SD), and the two-arm common-variance t test with the printed mean difference. [Compatible sums](compatible.csv) depend on those conventions. They do not identify any person's score. If several sums fit a descriptive number, the script centers that display over the distinct fits and takes outer limits for bounds. The early QOL sums are unique under these checks.

| Cumulative QOL change sum | A | P |
|---|---:|---:|
| Week 24 | 77 in 100 | −9 in 99 |
| Week 48 | 92 in 98 | 15 in 98 |
| Week 72 | 48 in 97 | 53 in 98 |

In P the second change is (53−15)/98 = 0.388. In A the missing participant could have had any week-48 change in the observed −6 to +7 range. Thus the mean change among 97 lies between (48−92−6)/97 and (48−92+7)/97. [periods.csv](periods.csv) includes the 48-week version, in which the comparable switch contrast weakens. The unrounded columns are bounds conditional on compatible integer sums.

[verify.py](verify.py) independently uses only raw scores for the second period. The common 97 in A have mean at 48 between (98 × 11.05 − 21)/97 and (98 × 11.15 − 5)/97. Their week-72 mean lies between 10.55 and 10.65. In P the corresponding change lies between 0.30 and 0.50. The gap must lie between 0.597 and 1.164. No p-value convention is used.

### Stable differences, trends and covariance

Let D(t) be the A minus P difference in scores at week t. With fixed groups, differences of D are identical whether using levels or cumulative changes. In each calculation restrict to a common set. For appointments drawn from the 98 extension entrants, with sample counts nⱼ, at least 98 − Σ(98−nⱼ) people recur. Week 24 predates the extension and has complete measurements. Use the smallest guaranteed common set, removing values at the reported extrema for conservative bounds.

* [reversal.csv](reversal.csv) computes [D(24) − D(72)]/2 and later windows. A fixed starting gap cancels. No washout occurred. This is not an estimate from a conventional randomized crossover. Changes in the treatment effect with duration and differential natural trends can remain. The crude half-difference is 0.159 in units of the 06DB week-48 pooled change SD for QOL, 0.084 for QMG and 0.022 for FRS, retaining each scale's original direction. Bounds overlap.
* [windows.csv](windows.csv) compares consecutive 24-week changes in the P-minus-A direction. [curvature.csv](curvature.csv) asks whether the switch-window gap exceeds the preceding one. This is 2D(48) − D(24) − D(72) on the same people. The estimate is +0.756 from available means. Same-set bounds are +0.319 to +1.276 using compatible sums. For a second check take printed group differences ±0.05. If m of n remain, the group mean shifts by (n−m)/m times the full mean minus the excluded mean. With the reported change extrema, the lower bound is 0.50 − 2 × 6.15/97 − 3 × 7.85/97 − 7.15/98 = +0.057. The analogous comparison with the next window is less stable. Requiring all four visits and comparing the switch with both neighbors allows zero. QMG and FRS lack a guaranteed corresponding sign.
* [switch.csv](switch.csv), [serial.csv](serial.csv) and [curvature_uncertainty.csv](curvature_uncertainty.csv) vary the equicorrelation ρ among changes since baseline. For coefficients cᵢ, SDs sᵢ and common count n, each arm contributes [(1−ρ)Σ(cᵢsᵢ)² + ρ(Σcᵢsᵢ)²]/n to the variance. Use the full earlier SD as a proxy for the unknown subset SD except in the maximal case, which inflates by up to sqrt[(n_full−1)/(n_subset−1)] and uses the sum of absolute weighted SDs. Both arms contribute separately. Nominal t intervals use the smaller group degrees of freedom. At ρ=.50 the switch interval is approximately −0.03 to +1.70, at .75 about +0.22 to +1.45. The adjacent-window comparison spans zero even at .75. These are illustrative sensitivity intervals. The selected comparisons have no multiplicity protection.

### Baseline and separate trial

[alternatives.py](alternatives.py) recovers within-arm covariance between baseline B and change C from [Var(final) − Var(B) − Var(C)]/2. A common-slope regression of C on baseline and group uses pooled centered sums of squares and products. Subtract the slope times the baseline gap from the original change contrast. Model intervals assume a common error variance. In [blind.csv](blind.csv), unadjusted intervals use the sum of independent mean variances and smaller within-arm degrees of freedom. An illustrative inverse-variance mean combines only the separate blinded trials. The estimates may target different populations. The 11DB efficacy table includes 41 active pairs at 24 weeks and 40 at 48, with 42 placebo pairs at each. Its active safety denominator is 42. For alignment I use each endpoint's own denominator and no model adjustment at 48 when the subset baseline is uncertain.

All estimates concern observed aggregate outcomes. Clinical importance, adverse-event mechanisms, individual responses and treatment effects remain uncertain.
