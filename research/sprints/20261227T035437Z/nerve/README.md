# Does repeat length help interpret a sensory nerve test?

**Working result · 27 December 2026 · Exploratory reanalysis of one public cohort.** [Original study](https://doi.org/10.1371/journal.pone.0122279) · [Tables 4 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC4374859/) · [Public S1 workbook](https://doi.org/10.1371/journal.pone.0122279.s001) · [Earlier prediction](../questions.md)

**Record age at testing separately from years of weakness.** The 87 men with nerve data have a recorded duration equal in every row to age at genetic diagnosis minus age at first weakness. There is no separate examination age in that sheet. At equal duration, the men with more than 49 CAG repeats were about 11 years younger at diagnosis. The published difference in sensory responses shrinks after accounting for this, but the data do not settle whether repeat length independently affects sensory neurons.

## One comparison changes meaning when age enters

A sensory nerve action potential (SNAP) measures an electrical response. Higher amplitude can be consistent with better preserved sensory axons. Compare >49 with ≤49 repeats, using available measurements for each right-sided nerve. Entries are differences in microvolts. The first column of estimates reproduces the duration-adjusted comparisons in Table 5. The second adds linear age at diagnosis. Its pointwise intervals use HC3 robust standard errors and a residual t reference. They are exploratory and correlated.

| Nerve | With a measurement | Duration only | Duration and age (95% interval) | Reduction in gap |
|---|---:|---:|---:|---:|
| Median | 84 | +6.10 | +3.16 (−1.47 to +7.79) | 48% |
| Ulnar | 82 | +2.90 | +1.82 (−0.31 to +3.94) | 37% |
| Sural | 84 | +4.21 | +2.64 (−0.66 to +5.95) | 37% |

The prediction that at least two estimates would shrink by half failed. These are changes between regression questions, not causal fractions. Age, repeat length, onset and selection into a symptomatic sample are related. Diagnosis age is only a proxy for test age. Conditioning on disease timing can itself introduce associations.

**Prediction for another participant in the same sample.** Adding the published binary split to age and duration reduced leave-one-person-out root mean squared error by less than 1% per sensory nerve. A continuous repeat count reduced error by about 5% for the ulnar nerve only. Its estimated +1.92 µV per five repeats (pointwise 95% interval +0.30 to +3.54) needs a separate test. The smallest robust P among the five continuous motor and sensory comparisons, .0205, would not pass a simple .01 Bonferroni threshold. This analysis does not measure prospective prediction of progression.

**How much overlap exists?** Require participants on opposite sides of 49 to be within three years of age at diagnosis and two years of duration, with each person used at most once. For each sensory nerve separately, at most 15 pairs can be formed. All maximum-size partner choices together allow a negative or positive mean difference. Restricting to those with the smallest sum of squared age and duration discrepancies yields positive average differences for each nerve. [Bounds for other tolerances](results/paired_bounds.csv) quantify sensitivity to the choice of comparable patients. They describe possible matched sets, not sampling uncertainty. Different nerves can select different people.

## A separate denominator issue

Table 4 lists 44/84 (52%) low sural responses. The footnote says participants over 60 were excluded. Sheet5 has 84 measured values, including three zeros, and three blanks. Of the 84, **59 are below 6 µV and 25 are at least 6 µV**. If 44 is the number below 6 in an eligible subset of those observations, at most 44 + 25 = 69 could be eligible. That subset's low fraction must be at least **44/69 (63.8%)**, even without knowing test ages. This bound depends on using those values, that cutoff and a common numerator and denominator.

Using diagnosis age as a proxy gives 44/67 if younger than 60 and 45/69 if 60 is included. Neither rule establishes the true testing ages. An all-measured denominator with an age-restricted numerator, an alternative tabulation or different source version could explain the discrepancy. Ask for the number tested, number eligible, cutoff and numerator on the same rows before quoting an age-specific frequency. Table 4 labels some sensory amplitudes in mV. We use µV as in its reference ranges, Table 5 and the workbook.

## Reproduce

Use a local copy of S1. Python 3.12 with xlrd, NumPy, SciPy and pandas. Keep assertions on. Each script accepts the file path followed by an optional output directory. The workbook stays outside this repository.

- [study.py](study.py) verifies the file hash, both age identities and all ten published adjusted means within rounding. [Reconstruction](results/reproduce.csv) · [model variations](results/coefficients.csv) · [timing](results/timing.csv)
- [match.py](match.py) uses optimal assignments for maximum coverage, then separately minimizes and maximizes the difference. A second calculation optimizes age and duration balance first. The program checks the solver against 120 small synthetic cases by enumeration. Limit 100 effectively removes a restriction.
- [threshold.py](threshold.py) calculates the denominator bound and [proxy-age sensitivity](results/age_threshold.csv). Tolerance is the allowed difference in whole years between test age and the proxy, applied separately to each observation. It is an assumption.

All summaries are aggregate. The same participants underlie multiple estimates. No treatment decision or individual prognosis follows.

[How the result compares with other SBMA cohorts and an external age curve](context.md)
