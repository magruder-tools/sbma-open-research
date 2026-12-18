# R03 | Can one missing observation account for 14 apparent changes of model?

AI-assisted preliminary results · 18 December 2026 UTC · One published table, including all controls · [P10–12 and P16](../partial/) · [P40](../age/)

**A single missing observation passes an unusually specific test.** Every functional item has a different implied correlation with the adjustment variable in the two UCL analysis blocks. Yet all 14 changes fit losing the same fraction of the adjustment variable's variation, down to a few parts in a quadrillion at one candidate value. There is strong internal evidence for a difference in which observations were usable. We cannot establish the unit of observation or name the adjustment variable.

A replication team should request a compact table of overlap between analyses, the formula and the visit rule. The lab–item block could use 16 observations contained in the 17 used for protein–item associations. **Protein–lab associations also appear to use 17** and could omit a different observation. Nothing here changes the opposite signs for EDA2R and creatinine in UCL and NIH.

## What was predicted and when

At 02:31–02:33, after seeing [P11–12](../partial/), we noticed 16 × 32,948 − 17 × 30,679 = 75². That is necessary if two candidate dispersions of a common integer covariate came from nested samples. We predicted the 14 paired item constraints would also fit and proposed a check of the total score as covariate. At 09:55, after seeing [P40](../age/), we predicted one common retention interval even allowing a continuous covariate. The forecast value **521,543 / 527,168 = 0.9893297772** comes from the same study. This is a check on previously unused relations among published statistics. It is not independent replication.

## R03a | Test a continuous covariate first

At 10:20 we used both r and the t-derived partial correlations in [the Fig4 workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), A2:F1222. Assume ordinary unweighted Pearson correlations, one adjustment variable H in an ordinary regression with intercept, and the same coding on overlapping records. In the 560 protein–item cells the residual degrees of freedom imply 17 observations. In the 42 lab–item cells they imply 16. P16 estimates the correlation of H with each item in both blocks, up to one common sign per block. Call those two vectors u and v respectively.

Let S be a centered sum of squares. Suppose the 17 observations include all 16. Write a² = S₁₆(H)/S₁₇(H) and q² = S₁₆(X)/S₁₇(X) for item X. Adding one observation adds a rank-one term to the centered sum-of-products matrix. For each item this implies

    u = a q v ± √(1 − a²) √(1 − q²).

The ± may differ by item. Each item has [five raw scores from 0 to 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/), Results and Table 1. Starting with (0,0), iterate the aggregate sum and sum of squares 16 times by adding (i, i²) for each possible score i. Check every one-step extension. Discard zero denominators. This leaves **1,253 distinct q²**. There is no corresponding grid assumption for H.

Set a = cos θ, with 0 ≤ θ ≤ π/2. For each item, each q and both signs, the right side becomes a scaled cosine with a phase shift. Intersect the allowed intervals for all items after taking their own unions. Repeat with v negated. The two estimated loading errors together are below 2.1 × 10⁻⁸ under [P16's precision model](../partial/). Since aq ≤ 1, that is a conservative absolute tolerance. The code adds small numerical padding.

| Allowed error | Number of common intervals | Lowest to highest retained fraction a² | Leave-one-out tests with one interval |
|---:|---:|---:|---:|
| 2.1 × 10⁻⁸ | 1 | .9893297653 to .9893297891 | 14/14 |
| 10⁻⁷ | 1 | .9893297207 to .9893298338 | 14/14 |
| 10⁻⁶ | 1 | .9893292118 to .9893303426 | 14/14 |
| 10⁻⁵ | 1 | .9893241226 to .9893354306 | 14/14 |
| 10⁻⁴ | 244 | .8495604784 to .9906486252 | 0/14 |

At the forecast fraction, a direct calculation on point estimates has maximum absolute discrepancy 6.71 × 10⁻¹⁵. Splitting by the first and last seven alphabetical items and by alternate items yields one compatible interval in each half through 10⁻⁶ tolerance. The opposite global sign has no common interval. The width measures consistency with reported digits, **without sampling uncertainty**. It is not a confidence interval.

## R03b | Could the extra variable be the total score?

At 10:20 a simple bound ruled out the usual total under these assumptions. Define D(H) = n S(H). If H is a sum of items, take inner products with its own centered unit vector. Since each item is between 0 and 4, its centered norm is at most 2√n. Thus

    √D(H) ≤ 2 n Σ |corr(H,X)|.

At n = 16 this gives at most 168.88, including the error allowance. The total would be an integer variable. [P40](../age/) finds that the smallest admissible integer dispersion is 30,679, with square root **175.15**. All larger values also fail. Changing the overall scale or reversing item directions cannot resolve this contradiction. A different scoring system or weighting might.

## R03c | Allow every alternative pairing its own best fit

At 10:21 we let all 14! = 87,178,291,200 item pairings compete. This checks specificity of the algebra. It supplies no randomization P value. Individual items have different distributions, and the forecast came from the same workbook.

| Absolute error | Pairings at forecast fraction | Pairings at any fraction |
|---:|---:|---:|
| 2.1 × 10⁻⁸ | 1 | 1 |
| 10⁻⁷ | 1 | 1 |
| 10⁻⁶ | 1 | 1 |
| 10⁻⁵ | 2 | 4 |
| 10⁻⁴ | 24 | Unexamined |

The sole pairing at tight precision is the published one. At fixed retention we count perfect matchings by dynamic programming. For a free value, sweep every endpoint of the intervals for every possible item pairing. Adding an edge may create a matching. Removing one cannot. At a common endpoint add before removing. Retain distinct complete matchings across the sweep. The sign choices use the orientation conventions in P16. No correspondence between people is sought.

## R03d | Check the integer version separately

At 10:21 we used the 34 and 15 candidate D(H) values from P40 through seven million. For C = n ΣHX − ΣH ΣX, an integer, r = C / √[D(H) D(X)]. At these scales the nearest C is the only possible one at the stated tolerance. The same rank-one update requires

    [16 C₁₇ − 17 C₁₆]² = [16 D₁₇(H) − 17 D₁₆(H)] [16 D₁₇(X) − 17 D₁₆(X)].

Just **14 of 510** candidate pairs give a nonnegative square in the first bracket on the right. All 14 satisfy this covariance condition for all items. They are simply 32,948 and 30,679 multiplied by the same square from 1² to 14². The scale is unresolved. Passing these necessary conditions does not establish the existence of a full joint data matrix. We have no individual observations or participant identities.

**Current impact 5/10** for R03a–d. High confidence in the conditional arithmetic. Moderate confidence that omission of a common record explains these particular two blocks. The strongest objection is that the effective regression, preprocessing or coding might differ. Distinct regressions can share an effective adjustment direction. Even perfect numerical agreement would not establish time order, independence or cohort overlap by itself. **Potential 6/10** if analysis metadata confirm the denominators, and common-visit testing resolves which clinical signals transport.

## Sources and replay

[Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383), Table 1 p. 3, Figure 4 p. 7 and Methods pp. 11–12, and the linked workbook were inspected. See [P01–04](../traits/) for the population and reporting discrepancies. The group summaries are sufficient. No original patient data or analysis code was available.

Keep sibling folders `age`, `partial` and `traits`, including [P40's candidate table](../age/results/integer_candidates.csv). Use Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and openpyxl 3.1.5. Run from this folder with the original workbook.

    python -B test.py jci.insight.176383.sdval.xlsx
    python -B pairings.py jci.insight.176383.sdval.xlsx
    python -B integers.py jci.insight.176383.sdval.xlsx

Outputs are [retention](retention.csv), [pairing counts](pairings.csv) and [integer checks](integer_pairs.csv). The script reports aggregate consistency tests only.

**Version check at 10:54 UTC.** R03–05 first used NumPy 2.5.5. All eight scripts also ran with 2.3.5. The decision columns agree. Maximum difference among numeric columns was under 1.2 × 10⁻¹¹.
