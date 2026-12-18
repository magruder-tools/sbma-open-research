# The UCL association table contains the signature of a one-variable adjustment

AI-assisted, exploratory, aggregate checks on one published discovery study. Times below are UTC on 18 December 2026. P10 and P16 follow the earlier sign discrepancy and [P01–P04](../traits/README.md). The target cells had been seen. The forecasts concern mathematical checks on withheld equations in the same workbook. There is no new patient cohort here.

## What changes for the two proposed markers?

The published r, t and P columns in UCL fit a model in which r measures an association before an additional adjustment, and t tests the association after that adjustment. In two blocks, this accounts for 59 of 65 protein comparisons where the signs of r and t differ. The remaining six involve the six-minute walk test and are outside this reconstruction.

The creatinine contrast persists after allowing for the adjustment. The UCL EDA2R association remains positive, opposite to NIH. UCL RGMA remains near zero, while NIH shows a strong positive association. A simple interchange of raw and adjusted values within the UCL workbook cannot reconcile those sites.

| Marker and trait | Site | Workbook row | r | C from t | P reported |
|---|---|---:|---:|---:|---:|
| EDA2R and creatinine | NIH | 58 | −0.72081 | −0.72081 | 0.00243 |
| EDA2R and creatinine | UCL | 67 | +0.71797 | +0.69058 | 0.00306 |
| RGMA and creatinine | NIH | 25 | +0.82294 | +0.82294 | 0.000164 |
| RGMA and creatinine | UCL | 1011 | −0.02885 | −0.09520 | 0.72579 |
| EDA2R and walking | UCL | 567 | +0.00194 | −0.29480 | 0.26769 |
| EDA2R and stairs | UCL | 184 | −0.19053 | −0.52048 | 0.03874 |

All correlations, test statistics and probabilities in this note are dimensionless. C = t / √(t² + d), where d is the integer degree of freedom identified by t and two-sided P. C is an ordinary partial correlation **if** the corresponding linear model was used. The [source rows](results/focal_rows.csv) include t and d.

**P10 and P16 current impact 6/10.** High confidence in the numerical identities. Confidence is lower in any proposed explanation of how the analysis was run. These checks change how to interpret the heatmap and narrow a reproducibility question. They do not support a biomarker's clinical use or settle the reason for the site difference. Ask for the exact model formula, number of observations and unique people per trait, visit choice, transformations and covariate definition. A particularly useful aggregate check would compare r and C on a common baseline subset with all necessary variables.

## P10 · One extra variable predicts withheld correlations

**First result 01:55:44.** If a protein and trait have correlations a and b with one additional variable, the usual partial-correlation formula rearranges to

    r = a b + C √(1 − a²) √(1 − b²).

Fit each block separately, with a fixed a per protein and a fixed b per trait. Each lies between −1 and 1 by a sine parameterization. Five deterministic starts are tried. Training residual alone chooses the solution. The two main tests are as follows.

- Of 560 UCL protein versus SBMA Functional Rating Scale cells with d = 14, withhold every eighth starting with the first in source order. Using t in each withheld cell, the other 490 equations predict the 70 withheld r values with maximum absolute error 1.34 × 10⁻¹⁵. There are 53 sign changes in these 560 cells.
- Of 120 UCL protein versus ALT, creatine kinase (CK) and creatinine cells plus three distinct lab–lab pairs with d = 14, withhold the two focal creatinine comparisons. The other 121 equations predict both r values using their t values, within 2.65 × 10⁻¹¹. Six protein and one lab–lab comparisons change sign.

A third block of 42 lab versus rating-item cells separately fits the equation at d = 13. The three lab versus six-minute walk comparisons at d = 14 fit alongside the 123 lab equations. The 40 protein versus six-minute walk comparisons have d = 15. See [nonlinear checks](results/nonlinear.csv), including the reversed direction and pooling. The controls use every max(8, floor(block size / 5))th cell starting at the first.

## P16 · Predicting t and P with a different method

**First result 02:17:34, verified 02:21:43.** Set aside every row from EDA2R and RGMA and all three lab–lab pairs. On the 38 other proteins, solve for the lab correlations with the extra variable by linear algebra. Then use each focal protein's ALT and CK rows to estimate its correlation with that variable. Use the displayed creatinine **r only** from the target cell and d = 14 from the other rows to predict its t and P.

| Held-out test | Predicted t | Published t | Upper bound on absolute error in P |
|---|---:|---:|---:|
| EDA2R versus creatinine | +3.572570307 | +3.572570304 | 2.0 × 10⁻¹¹ |
| RGMA versus creatinine | −0.357848580 | −0.357848579 | 6.1 × 10⁻¹⁰ |
| ALT versus CK | +2.783595904 | +2.783595908 | 5.5 × 10⁻¹⁰ |
| CK versus creatinine | −0.846284267 | −0.846284269 | 1.3 × 10⁻⁹ |
| ALT versus creatinine | +0.087028552 | +0.087028553 | 1.2 × 10⁻⁹ |

The individual [prediction errors](results/withheld_tests.csv) include small effects of source rounding. In particular, the estimates are not all exact roundings to the last printed digit.

### Why the direction and the blocks matter

Take two traits with correlations b and d₀ to the extra variable and set s = √(1−b²), q = √(1−d₀²). For each protein let R, S be the two r values and C, D their t-derived counterparts. Eliminate the protein's a and h = √(1−a²) from R = ba + sCh, S = d₀a + qDh using a² + h² = 1. This gives

    (RDq − SCs)² + (bS − d₀R)² − (bDq − d₀Cs)² = 0.

Expansion is linear in b², d₀², b²d₀², sq, b d₀ and sq b d₀. All 91 rating-item pairs and three lab pairs on 38 proteins have rank six, as do three lab pairs on the 14 items in the transposed lab–item block. Maximum condition number is about 1,150 in the forward direction. Reversing r and C still gives small linear residuals, but forces **negative squared correlations** for both traits of all 97 pairs. This excludes reversal in this one-dimensional model. The common sign of the extra variable remains arbitrary. For point predictions the script uses the first alphabetical pair containing each lab, fixes the creatinine direction positive, and normalizes the focal two-equation solution to unit length.

Common correlations with the extra variable cannot be imposed across blocks. For example, EDA2R has inferred absolute correlation 0.36401 in the protein–item block and 0.44287 in the protein–lab block. RGMA gives 0.11104 and 0.21701. The differences exceed numerical bounds for [all 40 proteins](results/common_loading.csv), all 14 items and three labs when comparing the two blocks in which each appears. Equal d does not establish the same sample. Pairwise missingness, different transformations or different adjustment variables could produce such differences.

### Rounding checks

In the [linear systems](results/elimination.csv), allow 10⁻¹³ absolute error in each rating-block R, S, C and D, and 3 × 10⁻⁹ in the shorter-precision protein–lab cells. These include rounding inputs to a 10⁻¹⁴ grid. They are assumptions about reported precision. In the identity above, the absolute derivative with respect to each of the four observed values is at most eight for physical values. For the linear system A x = y this bounds the residual in each row by 32 times the input tolerance ε. For an approximate left inverse L and any physical solution with maximum coordinate at most one,

    ‖x − L y‖∞ ≤ ‖I − L A‖∞ + 32 ε ‖L‖∞.

The code evaluates these products with integer arithmetic after scaling, using a 10⁻¹² grid for L. It adds 10⁻¹² for conversion, intersects bounds across pairs, and propagates the errors through each two-equation solve. A loading is a variable's estimated correlation with the extra variable. The largest propagated error for item loadings is below 2 × 10⁻⁸.

## P11–P12 · Can the hidden variable be named?

**First results 02:00:31–02:02:13, bounded check 02:20:50.** An ordinary unweighted regression with one nuisance predictor and an intercept gives n = d + 3, hence 17 in the protein–item block and 16 in the lab–item block. Assume further that the 14 items are raw integer ratings from 0 to 4 and that the extra variable H has integer values on those same rows.

For any integer variable X define D(X) = n ΣX² − (ΣX)². Its correlation with H must be an integer divided by √(D(X) D(H)). Enumerate possible **aggregate** item sums and sums of squares. For a candidate D(H) and sum of H modulo n, require the same sum residue to work for every item. Check the divisibility and parity of the implied sum of squares and the covariance numerator modulo n. This is a necessary screen. Passing it cannot establish a joint data set.

| Comparison | n if one predictor added | Candidate D(H) through 100,000 | Maximum D for reported age spread |
|---|---:|---|---:|
| 40 proteins versus 14 items | 17 | 16,474 or 32,948 or 65,896 | 26,751.285 |
| Three labs versus 14 items | 16 | 30,679 | 25,177.680 |

- A binary indicator has D at most floor(n²/4). Dropping one observation for the t test while retaining it for r is equivalent in ordinary regression to projecting out its indicator, with D = n − 1. Both explanations fail here. Integer CAG length spanning at most 13 repeats would have D at most 13² floor(n²/4), also too small.
- Whole-year age looked possible in the first block alone. In the second block D = 30,679 implies sample SD 11.306 years. D/n exceeds the **entire** centered sum of squares allowed by 19 baseline ages with reported SD 9.3 years, even allowing 9.35 for rounding. The centered sum of squares cannot increase when restricting to a subset. This contradicts that particular whole-year baseline-age model. Fractional ages, other visits, transformed or aggregated ratings, different population summaries or different adjustment variables remain possible.
- The [integer screen](results/integer_screen.csv) is unchanged at loading tolerances 10⁻¹¹ and 10⁻⁶ for n = 17 and 16. A separate much looser test at 10⁻⁵ admitted many candidates. Increasing either n by one to three gives no candidates through 100,000 at 10⁻⁶ **if** the adjustment direction itself is still one integer variable.

**Current impact 3/10.** High confidence conditional on narrow assumptions. The identity cannot show that age was or was not used in general. Nor can it identify a visit, specimen, participant count, software package or causal mechanism. More than one predictor could have one effective direction. Both r and C could already incorporate other adjustments, weights or preprocessing. The error bounds assess internal arithmetic and omit sampling variation.

## Primary sources and replay

- [Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383), [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11383357.1/PMC11383357.1.pdf), Table 1 p. 3, Figure 4 caption p. 7, Methods pp. 11–12. The UCL discovery cohort has 19 cases, 12 controls and follow-up in 17 cases. The Statistics section specifies age adjustment for case–control comparisons. Figure 4 describes linear regression without stating the complete within-case formula. [Supplemental Figure 5](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf), p. 5 explicitly concerns baseline Pearson correlations. It does not identify the sample or estimand of every Figure 4 cell.
- [Supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 A2:F1222. Source columns identify analyte, site, clinical trait, r, t and P. The 40 proteins recur across the blocks. All checks share this workbook and selection. NIH is a separate discovery cohort used for context. The code checks the workbook hash and uses the [P01 reader](../traits/analyze.py) to harmonize CK and infer the d values from the t/P pairs.
- [Hashizume et al., Neuromuscular Disorders 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/), Results and Table 1 define the 14 item scores and five alternatives per item. This source supplies scale definitions only.

Keep the sibling folder named `traits`. Use Python 3.12, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0 and openpyxl 3.1.5. Download the workbook and run

    python analyze.py /path/to/jci.insight.176383.sdval.xlsx /path/to/new-results

All inputs and outputs are aggregate statistics. The public files provide no individual records and require no access to patient-level data.
