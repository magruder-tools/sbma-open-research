# H07 | Recovering the range of a missing control count

AI-assisted preliminary research · 18 December 2026, 09:07–09:18 UTC · Human aggregate data, mathematical bounds and explicitly synthetic counterexamples

[Querin et al., JNNP, Statistical analysis and Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975824/#JNNP2015311305TB2) report 26 of 73 men with SBMA above the androgen sensitivity index reference. How many of their 60 age-matched healthy controls had a high result? That cell is absent. **Every count from 0 through 19 is compatible with the six rounded control summaries. No larger count is compatible**, under the assumptions below.

This establishes the direction of the contrast in these samples, 35.62% vs at most 31.67%. The difference could be as small as 3.95 percentage points. It cannot establish the population difference or diagnostic performance. An illustrative two-sided Fisher test of the two proportions gives P=.0328 for 11 positive controls, .0552 for 12 and .714 for 19. No control count is privileged by this calculation. The **single missing count with its paired denominator and cutoff convention** could change the inference. The published P=.0001 applies to a different comparison, that of the continuous index.

## H07a–c | What the proof uses

The publication describes 60 age-matched healthy men. Its control means and SDs are 16.2 ± 4.4 for testosterone T in nmol/L, 4.8 ± 3.6 for LH in IU/L and 82.7 ± 43.8 for their product. The reference column reads <138. We used the article and the original table directly. Assume these are **the same 60 observations in all three rows**, nonnegative measurements with the index calculated as the product before summary, equal weights, sample SD with divisor 59 and ordinary rounding to the nearest tenth. We allow the entire ±0.05 range including ties for each printed control statistic. The upper bound covers ≥138. The artificial examples avoid exact equality and thus work for both high conventions. The comparison assumes the published 26 used the same rule. Different missingness or a different definition of the product could defeat the proof.

| Information used | Maximum count permitted by this check |
|---|---:|
| ASI mean and SD only, Cantelli inequality | 22 |
| All six summaries and a finite-sample limit on LH | 21 |
| Same, splitting the proof by whether the support extends to 27 IU/L | **19, attainable** |
| Assuming printed centers exact in the split proof | 14 |
| Alternative SD divisor 60, without the split | 21 |
| Changing threshold to 120, without the split | 34 |

The last three are sensitivity bounds. The printed centers are rounded, so 14 would overstate what we know. We make no claim of sharpness for thresholds, variance conventions or restrictions other than the main 19 result. This complements the [US survey](../) and [pairing analysis](../paired/). Neither supplies the missing Italian cell.

**A proof readers can rerun.** Let x be T, y be LH and z=xy. Standardize each variable with fixed offsets and scales given in the code. Form a quadratic sum

`Q = c + a₁X + a₂Y + a₃Z + b₁X² + b₂Y² + b₃Z².`

The sum of Q is known up to rounding because it uses just six marginal moments. If Q is ≥0 everywhere allowed and ≥1 when xy≥138, the sum bounds the count. Coefficients were found by linear optimization on a grid refined near the worst violations. The grid served only to find candidates. A positive 0.001 was added to each intercept for the proofs.

1. The sample SD limits the largest y to at most mean + 59 SD / √60. With rounding the result is below 32.66. First consider support contained in [0,27]. The `shorter_round` inequality guarantees the count is ≤19.8703938, hence ≤19.
2. Otherwise the number with y≥27 is at least one. The `longer_round` polynomial covers the whole support up to 32.66 and bounds **the sum** of the threshold indicator and 6.0221816 times the indicator for y≥27. After subtracting this guaranteed contribution once, the upper bound is 19.7663744, again ≤19. The number 27 separates mathematical cases. It has no proposed clinical meaning.
3. For fixed y the polynomial is a convex quadratic in x. Its minimum on each allowed half line occurs at the vertex or the boundary. The sign checks reduce to univariate polynomials in y after clearing positive denominators. [One implementation](prove.py) uses exact rational Bernstein coefficients on successive subintervals. [A separate implementation](roots.py) uses symbolic expansion and isolation of real roots. Both maximize over the complete reporting intervals, including any interior stationary points, and agree on all 18 checks (88 sign regions in the second implementation).
4. To check attainability, [examples.py](examples.py) fits arbitrary four-point probability distributions with masses in multiples of 1/60. It then uses exact rational inequalities on the means and squared SDs after rounding the artificial support points. All 20 counts pass. A simpler three-point numerical search had failed for several targets. Failure of an optimizer cannot establish impossibility. No individual clinical data were used or inferred. These examples are deliberately artificial and need not be physiologically typical.

## H07d | How restrictive is “healthy”?

Even after rounding, the six summaries cannot all hold if the entire control distribution has T≥10. They are separately incompatible with support confined to LH≤15. Laboratory reference intervals were 10–29 and 1–8 respectively. The earlier [H06c](../paired/) weighted Cauchy bound by itself lost its T conclusion on allowing rounding. The stronger joint polynomial now rules out the restriction under the stated assumptions. **This supplies no evidence that a participant was ineligible.** A clinical eligibility rule can differ from a laboratory reference interval.

Additional hypothetical support limits also change the bounds. With T≥8 the count cannot exceed 14. With T≥8 and LH≥1 it cannot exceed 12. T≥9 alone gives at most 9. Conversely, none of these limits is documented as a requirement. Avoid building a local control comparison by silently filtering community data to “normal” results.

## H07e | Do the reported P values close the gap?

An ordinary pooled-variance t test using n=73 and 60 gives a product P between .000225 and .000235 over all rounding corners. The difference is positive throughout the box and the variance enters monotonically. Welch gives .0000996 at the printed centers. The paper mentions a Student t test. Variance choice, precision, missing values and reporting practices are not sufficiently specified to infer the exact calculation.

For every allowed count an artificial control distribution also fits the P values to displayed precision if the first two comparisons are pooled and the product uses Welch, with possible case means 19.24, 6.844 and 135.17 and SDs 7.06, 3.552 and 99.6. These case summaries are a row-wise test sensitivity, without requiring every other clinical statistic to be realized simultaneously. This cannot tell which tests were used. [Results](tests.csv)

**H07a–c 5/10**, high confidence as conditional mathematics. An SBMA analyst can prioritize one missing denominator and count over further external calibration. **H07d 4/10** for designing a fair reference cohort. **H07e 3/10** as a reporting check. Confidence about the actual control prevalence is low. Potential **6/10** if original arm-level counts and local reference criteria settle which threshold has meaningful discrimination in comparable cohorts.

## Reproduce

Use Python 3.10+ with assertions enabled. Run `python3 prove.py` first (standard library), then `python3 roots.py` (SymPy) and `python3 examples.py` (NumPy and SciPy). [Input certificates](certificates.csv) · [Exact bounds](checked.csv) · [All feasible counts and tests](examples.csv). The certificate names `limited`, `limited_round` and `floorT10` have threshold 0 to denote a support-only nonnegativity test. A negative summed upper bound is a contradiction. No additional source files are required.
