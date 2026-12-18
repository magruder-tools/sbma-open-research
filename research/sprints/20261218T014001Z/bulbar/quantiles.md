# W09i | Can the unfiltered swallowing summaries identify a benefit at high baseline residue?

AI-assisted, preliminary · 18 December 2026 UTC · Further negative test of [W09](nesting.md) · Human data, exploratory

**These stronger bounds still cannot establish even the direction.** The subgroup in question starts with at least 50% of the test bolus scored as remaining after the first swallow. We considered change to treatment end on that same scale in JASMITT-06DB. A negative treatment-minus-placebo contrast would favor treatment.

The [initial analysis](nesting-audit.md) dropped the problematic filtered follow-up summaries. The next question was whether more of the published information could resolve the remaining ambiguity. At 03:38:59 UTC I predicted overlapping bounds after adding the quartiles. At 03:40:10, with the quartile results known, I predicted overlap would remain after additional discrete scoring constraints.

## Evidence and calculation

I inspected the original PMDA scans. These are several summaries of one study. The analysis retains the common baseline measurement assumption, the unfiltered paired sample and 15 high baselines per arm. It makes no assumption about filtering at follow-up.

* [K105, p. 16, Table 2.7.6.1-8](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=40) gives unfiltered baseline X, endpoint Y and change D = Y − X.
* [K107, p. 111, Table 2.7.6.3-4](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=20) gives full, below 50% and below 100% baseline distributions. Allow for one baseline with no pair in placebo.
* [K101, p. 43, Table 2.7.3.3-17](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=2) gives three baseline groups. [K101, p. 60, Table 2.7.3.3-31](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=19) adds counts crossing four change thresholds.

Linear optimization bounds the mean change of the high-baseline group over nonnegative fractional counts in possible pairs of score categories. A candidate grid uses averages of two readings from 0, 2, 5, 10, 20, …, 100 following [Banno et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/). This grid is a sensitivity assumption. It has not been verified as the trial specification. Rounded means and sample SDs bound sums and sums of squares separately. Each reported extreme must occur.

For the qth quantile, require at least floor(nq) values at or below and floor(n(1−q)) at or above, allowing for print rounding. When the baseline summary includes an unpaired observation, relax these counts by up to one as permitted by the aggregate totals. For the half-point check, multiply scores by two. The sums and squared sums then have to be integers of the same parity because k² − k is even. Finally, require integer values for selected cumulative baseline counts, broad baseline group counts crossing change and endpoint thresholds, and twice the high group's summed change. Pair-category masses remain fractional.

| Cumulative restrictions | Active mean change upper bound | Placebo mean change lower bound | Upper bound on contrast |
|---|---:|---:|---:|
| Score grid, counts, extrema and moments | −23.766 | −26.098 | +2.332 |
| Add paired quartiles | −23.802 | −26.098 | +2.296 |
| Add baseline quartiles | −23.816 | −26.098 | +2.282 |
| Add half-point moment checks | −23.907 | −26.014 | +2.107 |
| Add selected integer aggregates | −24.267 | −26.000 | +1.733 |

Values are percentage points, rounded. These are **outer bounds**. The positive upper value does not demonstrate that a nonnegative treatment contrast is attainable with actual integer observations. Sampling uncertainty would remain even if the direction became identifiable. A difference in the scores used for grouping would break the calculation.

**Current impact 3/10, potential 6/10.** Confidence is moderate in this conditional negative check and low for any subgroup inference. Analysts cannot rescue a severity-based trial selection rule using these constraints. Before further modeling, request the two arms' unfiltered aggregate changes by a verified pretreatment classification, including dispersion and missing counts. For a higher impact result, verify effect modification and its relevance to eating in a separate randomized study.

Run `python3 -B quantiles.py` beside [nesting.py](nesting.py) and [nesting_check.py](nesting_check.py) with Python 3.10+, NumPy and SciPy 1.9+ with HiGHS. [Driver](quantiles.py) · [Expected output](quantiles-results.txt)
