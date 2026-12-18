# A possible 59-record UCL model behind the SBMA case–control results

AI-assisted preliminary analysis of published aggregate statistics. Times are UTC on 18 December 2026. No participant measurements were used or recovered.

**Decision.** Ask for the UCL count of records and distinct contributors entering each analysis, the fixed-effect formula, age units and handling of missing covariates. Request a count of mixed models whose participant variance estimate was zero. A common model using **11 control and 48 SBMA records** explains a striking numerical pattern in 119 case–control results, under explicit conditions. The published UCL study lists 12 controls and 19 people with SBMA, with repeated case visits. Different analyses can legitimately include different sets of samples.

**What is established.** In the supporting workbook, 119 of 2,923 UCL protein rows have effective t degrees of freedom equal to 56 to high precision. All 119 coefficients share an unusual numerical grid. All 119 standard errors meet a separate integer relation on that grid. None of the other 2,804 UCL rows or 2,939 NIH rows (2,925 proteins and 14 laboratory measurements) passes both checks. This is strong evidence of a shared computational pattern in those 119 rows.

**What remains conditional.** The 11/48 result assumes a particular model. It does not identify donors, prove a visit was discarded, or establish the age variable or even that the model was the same for the remaining proteins. **None of the 119 is among the 40 selected markers.** This result cannot assign a denominator directly to EDA2R, RGMA or their clinical associations.

**Current impact 5/10, potential 6/10.** High confidence in the arithmetic, moderate confidence in the model explanation, low confidence about any reason for a change in counts. A study analyst could test the explanation immediately with the model frame and singular-fit flags. A future validation study should specify separately the number assayed, the number with each required covariate, the count after quality control and the records included in each test. Estimate baseline discrimination in a separate set of people.

## P30–P31 · A common coefficient grid

**Forecast 03:03:12, first result 03:03:15, wider test 03:04:09–03:04:45.** For each UCL row invert the two-sided Student t tail from the published t and raw P. At 56 degrees of freedom, the largest absolute P discrepancy among the 119 rows is 2.02×10⁻¹³. At 55 and 57 the smallest discrepancy is over 10⁻⁷. An ordinary unadjusted difference of means on a four-decimal input grid fails across 8–19 controls and 32–55 case records. This contrasts with the [NIH result](../case_control/README.md).

If a fixed-effects design and the scaled outcome are integers, Cramer's rule gives a shared denominator for the fitted coefficients. Start with log₂ measurements scaled by 10,000, as suggested by the NIH calculation. No common denominator through ten million fit the strict screen. Widening the search through **one billion**, only two integers M placed every one of the 20 smallest absolute UCL coefficients within 0.1 of an integer after multiplying by 10,000 M. They were

    D = 452,841,853         and         2D = 905,683,706.

At D, the maximum distance for these 20 was 0.00381 or less. The 99 remaining coefficients all fit within 0.04283. Adjacent values D−1 and D+1 fit only 24 and 23 of those 99 at tolerance 0.1. [Coefficient checks](results/coefficient_search.csv) give the counts. The 99 are a check within the same material. There was no independent cohort split and no assumption of random decimal digits. The tolerance and upper limits are search choices.

## P32 · The standard errors impose a second constraint

**Forecast 03:06:00, first result 03:06:05.** Suppose the 119 rows reduce to ordinary unweighted least squares with an intercept and a binary group indicator. All other columns are integer-valued after allowed rescaling and centering. Let X be this design and U the same design after dropping the group column. Write M = det(X′X) and C = det(U′U). Let β be the case coefficient in log₂ units, s its standard error and d = 56 the residual degrees of freedom. The outcome vector y in this derivation is in integer units of 0.0001.

Define three aggregate quantities.

    h = M × 10⁴ β
    K = M × residual sum of squares of y with X
    Q = C × residual sum of squares of y with U

All three must be integers. The first follows from Cramer's rule. The others are determinants of the Gram matrices after adjoining y to X or U. The group diagonal of (X′X)⁻¹ equals C/M. Adding the group term reduces the residual sum of squares by (10⁴β)² divided by C/M. Thus

    Q = M × 10⁸ (β² + d s²)
    M Q − h² = C K.

The second identity supplies the leverage. The reported β and s are not exact. A tiny error in s leaves thousands of possible integers for Q, but any such integer must give the right remainder when M Q is divided by C. This is a much narrower test.

With one additional integer covariate and group sizes a,b, n = a+b, write L for the absolute mean covariate difference multiplied by ab. Let W be the sum of the two within-group sums of squares of that covariate. Expanding the determinants gives

    M = ab W
    C = n W + L²/(ab)
    ab C − n M = L².

At d = 56 a full-rank model with these three columns would have n = 59. At M = D, using 8–17 controls and a mean contrast no greater than 120 integer units, 4,800 integer triples reached the variance check. **One** fit all 119 rows. Every other triple failed by the second row at the specified 5,000-unit Q allowance.

    a = 11         b = 48         L = 15,703         C = 51,068,662

The algebra is symmetric between groups. The reported cohort structure makes the smaller group the plausible control group. C/M = 0.112773724 is the implied multiplier from residual variance to squared standard error. [Initial search](results/initial_design_scan.csv) includes higher multiples.

## P33 · Recover the determinant without choosing group sizes

**Forecast 03:07:09, first result 03:07:36.** This post hoc reverse check does not start from the 11/48 split. For each of the 12 rows with smallest β² + 56s², consider Q integers within 30, 100 or 500 of the closest rounded value. Pair consecutive rows in this ordering. For each pair, compute all possible greatest common divisors of the two values M Q − h². Retain joint divisors at least one million.

For M = D, the six pairs give a common greatest divisor of **102,137,324**, even at ±500. For example, the first pair consists of C5 and SEPTIN9 (workbook rows 4683 and 4053), the next pair LPCAT2 and CREBZF (2667 and 3021). Repeating the exercise on the other UCL rows yields no such common divisor. See [all pair checks](results/reverse_gcd.csv).

Why divide that number by two? As M is odd, X′X is invertible modulo two. The residual projection is symmetric and idempotent modulo two. Its residual vector is orthogonal to the intercept and has even sum. Since squaring preserves a value modulo two, the residual sum of squares also vanishes modulo two, so K is even. Therefore C divides 51,068,662.

For an ordinary binary contrast, adding covariates cannot increase the residual information on the group indicator. Thus C/M ≥ 1/a + 1/b ≥ 4/n. For n ≤ 64 every proper divisor of 51,068,662 is too small. This leaves C uniquely within this check. Among n = 58 through 64 and all binary splits, only 59 with groups 11 and 48 makes ab C − n M a nonnegative integer square. This last step assumes just one additional integer covariate. More covariates change the determinant identity.

## P34 · Could this be age?

**Forecast 03:09:23, first result 03:09:35.** At the smallest candidate scale the pooled standard deviation of the covariate would be 122.6645 integer units and the absolute mean gap 29.7405 units. If those units were months of age, this corresponds to a pooled SD of 10.222 years and a gap of 2.478 years. These are plausible for this cohort. Other variables, units, transformations and larger determinants remain possible. A regression on years can also depend on ages recorded in whole months, since rescaling the covariate does not change the case coefficient.

The following check asks whether ages recorded in tenths of a year could fit the same smallest determinant. Table 1 reports 19 baseline cases, of whom 17 contributed one or two follow-ups, and 12 controls. Assume the fitted rows are a subset, the SDs are ordinary sample SDs, the age SDs describe baseline, and ages at later visits are baseline plus the elapsed time. Allow the displayed SDs to have rounded down from 9.35 and 10.75 years. Removing observations cannot increase a centered sum of squares. Using each baseline case at most three times, the baseline contribution is bounded by 3 × 18 × 9.35² for cases and 11 × 10.75² for controls.

For the elapsed-time contribution, allow mean interval 13.5 months and SD 4.85. In one interpretation of the table, there were at most 34 intervals. With two intervals x, y, elapsed times are x and x+y. The sum x²+(x+y)² is at most (3+√5)/2 times x²+y². Alternatively the table may summarize 17 individual mean intervals. The sum of squared elapsed times is then bounded by eight times the sum of those squared means. Combine baseline and elapsed-time norms by the triangle inequality within cases and add the control bound.

The resulting upper limits are **7,666** or **8,095 years²**, respectively. At ten units per year the required within-group sum is **8,577 years²**, above both limits. At twelve units per year it is **5,956 years²**, which fits these upper bounds. This check is sensitive to the source definitions of the summary statistics. It does not demonstrate that monthly age was used or that any particular calendar dates were involved. See [age sensitivity](results/age_sensitivity.csv).

## P35 · Falsification attempts and precision

**Forecast 03:11:33, first result 03:11:39, exact XML check 03:15:13.** Read the original decimal strings in the workbook XML, round h and find the closest permissible Q modulo 2C. The maximum Q correction is 1,859 or less. Recovering the aggregate coefficient, s and t using those integers gives maximum absolute differences 9.46×10⁻¹⁵, 4.97×10⁻¹⁶ and 2.37×10⁻¹⁴. Applying the same test to the other UCL rows, NIH proteins and NIH clinical tests yields no matches on Q even with an allowance of 5,000. See [group checks](results/group_checks.csv) and [row-level model errors](results/boundary_checks.csv). These are protein rows, with no participant rows.

Two additional searches challenge the choice of denominator.

1. Recompute the common divisor from the first three pairs at M = kD, k = 1 through 11, assuming h scales by k and allowing ±75k on Q for these small rows. Enumerate the compatible values of C using the lower bound above, allowing for the factor of two only when kD is odd. Check all 119 rows at ±5,000k and test the integer square for every split for n = 58–64. [Scaled divisor checks](results/scaled_gcd.csv) show some alternative C values are possible before imposing the single-covariate restriction.
2. Independently scan all splits at n = 59, allowing a mean covariate gap up to five pooled SDs, M = kD for k = 1 through 11 and four or five decimal outcome precision. Permit every integer h within 0.1k times the outcome scaling factor, and a Q tolerance of 100k times its square for the 12 smallest rows. This allows more than one h when precision changes. See [precision scan](results/precision_scan.csv).

Only k = 1, 4 and 9 fit the square and the other constraints in each search. They are simple rescalings of the same 11/48 solution. These are finite necessary-condition searches. The searches cannot exclude determinants outside the specified family, arbitrary precision, multiple fixed covariates, non-integer transformations, assay-specific record changes or weighted models. The congruences do not establish that the full data matrix is unique or even that any chosen interpretation of the latent variable is correct.

## P36 · Why 56 degrees of freedom can arise in a mixed model

**Forecast 03:12:29, source and synthetic checks 03:13–03:15.** The authors used lmerTest to account for repeated observations at UCL. In a random-intercept model, write the covariance as σ²(I + θ²ZZ′). If the fitted random-effect variance is zero, the group coefficient and its variance reduce to ordinary least squares under restricted maximum likelihood (REML). The variance of a contrast v is even in θ. At zero its θ derivative and the mixed θ–σ second derivative of the deviance vanish. The REML deviance has σ curvature 4(n−p)/σ² at the optimum, where p is the number of fixed-effect columns. With gradient 2v/σ, twice the inverse curvature for parameter variance and the Satterthwaite expression 2v² divided by the estimated variance of v, the denominator degrees of freedom reduce to n−p.

This is one explanation for the point mass at 56. Full maximum likelihood would give n in this calculation. Nonzero random effects, Kenward–Roger inference, weights or another covariance structure require separate analysis. The workbook does not supply variance estimates or singularity flags. The [synthetic check](results/synthetic_boundary.csv) numerically differentiates the random-intercept likelihood on unrelated artificial data with 24 records and three predictors, giving 21.000002 for REML and 24.000000 for ML. The script also verifies the determinant identities directly on 135 small artificial integer designs. No source data are simulated.

## Sources and replay

- [Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383), [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11383357.1/PMC11383357.1.pdf), Table 1 p. 3, Figure 2 p. 4, Statistics p. 12. The study describes age adjustment and a UCL mixed model for repeated samples. It does not state these inferred model counts.
- [Supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), sheet `Fig2 B.D+Fig3`, A3:H5864. Columns C–F give log₂ coefficient, standard error, t and raw P. `Fig4` columns A:B define the selected 40. All controls come from the same publication. See [ROC and detection denominators](../assay/README.md) for different views of these cohorts. A sample entering a detection fraction need not enter a regression.
- [Kuznetsova et al., Journal of Statistical Software](https://doi.org/10.18637/jss.v082.i13), cited by Tebbenkamp et al. as reference 50. The inspected [lmerTest 3.1-3 source](https://cran.r-project.org/src/contrib/Archive/lmerTest/lmerTest_3.1-3.tar.gz) has REML default in `R/lmer.R` line 116, the Hessian and Jacobian calculation at lines 174–204, the deviance and variance functions at lines 299–334 and Satterthwaite test in `R/contest.R` lines 257 and 292–297. The same defaults and test expressions are present in [version 3.2-1](https://cran.r-project.org/src/contrib/lmerTest_3.2-1.tar.gz). These were static checks. The historical source does not establish which version or options the original analysis used.

Run [analyze.py](analyze.py) with the original workbook and Python 3.12, numpy 2.3.5, scipy 1.17.0, pandas 2.2.3 and openpyxl 3.1.5. It checks the SHA-256 digest of the input. Use assertions.

    python analyze.py jci.insight.176383.sdval.xlsx new-results

The full command repeats the billion-denominator and scaled divisor searches. For a faster check, add `--quick` to verify the identified coefficients and repeat the smaller searches while taking the reported large-scan denominators and scaled common divisors as given. Final results use the full command.
