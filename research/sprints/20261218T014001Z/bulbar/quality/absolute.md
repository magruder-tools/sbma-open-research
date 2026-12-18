# W14l | Does the denominator explain the whole pattern?

AI-assisted, exploratory mathematical sensitivity test · 18 December 2026 UTC · [Percentage evidence and primary sources](percent.md) · [Code](covariance.py)

**The answer hinges on assumptions about which people contributed.** The reported physical summary changes can force a negative relation between starting score and percentage change. For the relation with **absolute point change**, I get a negative bound only under much tighter conditions. A second calculation allows exactly zero when the score range is relaxed. These findings concern one trial arm, with no test of differential treatment response.

## What would have to be true?

1. The 21 active participants contributing to Table 4 change also supply the 21 complete mean profiles in Supplemental Table 6 at 24 months and the 24-month percentage point in Supplemental Figure 1A. That figure averages their individual percentages.
2. The 21 belong to the 24 baseline respondents. Their approximate mean baseline score follows from the final domain means using conventional coefficients, giving 37.589, less the reported 2.1 change. A tolerance of .16 around 35.49 covers rounding the means and change by .055 each. This assumes that scoring system.
3. The physical summary range 16–58 in [Rhodes et al., Table 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/#T6) applies to those baseline scores, allowing a half-point margin. The same recruitment program does **not** prove that every respondent and visit match. This assumption needs verification.
4. The graph reading 11.9255% is within 0.5 percentage points. No error bar assumption is needed for the negative bound.

At 08:33 UTC, after seeing the graph but before looking at the absolute covariance, I expected a sign restriction only with plausible lower bounds on starting function and matched scoring. At 08:35 a search supported a narrow restriction. At 08:41 exact arithmetic checked it, and synthetic aggregate constructions challenged its necessity.

## A check that does not need participant data

Let x be baseline PCS, z the point change and y = 100 z/x. Take means over the 21 paired scores, with covariance using divisor 21. On 15.5 ≤ x ≤ 58.5, for any real z, the following upper bound holds.

```
(x − 35.49)(z − 2.1)
 ≤ −45.34
   − 2.93415 (x − 35.49) + 0.111833 (x − 34)²
   + 30.62992 (z − 2.1) + 0.532052 (z − 2.1)²
   − 9.21443 (y − 11.9255)
```

I found these coefficients by numerically minimizing an upper bound from six moments and then adding slack. This was an exploratory search, including alternative supports, error bars and graph tolerances. To check the result independently, subtract the left side from the right. The resulting quadratic in z has a positive leading coefficient. Its negative discriminant times x² is a quartic with zero real roots on the interval and positive value at 16. The code checks both facts with exact rational arithmetic.

Use the printed baseline SD 12.8 on 24 and change SD 6.1 on 21, with .055 tolerances. The three omitted baseline scores must account for a sum of deviations from 34 with magnitude at least 21 × 1.33 − 24 × .055 = 26.61. Thus their sum of squared deviations is at least 26.61²/3. The mean of (x − 34)² for the 21 is at most 169.754. The mean of (z − 2.1)² is at most (20/21) × 6.155² + .055². Taking expectations at all adverse endpoints and adding .16 × .055 to center at the true means gives **covariance ≤ −0.3878 points²**.

The magnitude could be tiny. At one point of graph error the upper bound becomes +4.22. Allowing .5 instead of .16 on the inferred paired baseline mean gives +1.21 at half a point of graph error. With support 14–61 the particular polynomial no longer certifies the sign. A positive upper bound alone is inconclusive. [Sensitivity table](results/certificate.csv)

## Could the inputs even coexist?

Two **synthetic** three-band calculations use the displayed central values, including the apparent arm-specific SE for the percentages as an extra stress test. Each matches the full baseline mean and variance, implied retained mean, point and fractional change means and variances, and a target covariance. Within-band nonnegative variances and symmetric deviations suffice. They test algebraic feasibility of the summary moments only. They neither reconstruct people nor jointly fit the eight item profiles, all visits, the control arm or the exact questionnaire score grid.

* A construction with baselines within 15.5–58.5 permits covariance −40.
* Extending the baseline support to 4–76 permits covariance zero at the same central moments, using a low starting band at 6. That is a mathematical stress test well outside the earlier observed range. There is no evidence anyone actually had such a score.

[Checks](results/illustrations.csv) · Run `python3 -B covariance.py` after installing SymPy and the [other dependencies](checks.md). The exact polynomial is sufficient to verify the inequality. The code also checks the feasibility examples.

**3/10.** High confidence in the conditional inequality, low confidence that every linking assumption holds. The distinction can prevent an ungrounded subgroup hypothesis. First obtain the mean and SD of paired baselines and the baseline–absolute change covariance in **both** trial arms. A negative within-arm covariance can arise from regression to the mean or scale limits.
