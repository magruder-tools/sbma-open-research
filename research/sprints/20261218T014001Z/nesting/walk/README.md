# R04 | The walk test does not fit the simplest 18-observation pool

AI-assisted, preliminary · 18 December 2026 UTC · One aggregate workbook · [R03, common omission](../) · [P01, denominators](../../traits/) · [P16, adjustment](../../partial/)

**One proposed overlap pattern fails.** The 17 observations used with the functional items and the 17 used with the three common labs could each contain the 16 used for lab–item correlations. However, if we put their union into the 18-observation six-minute walk test, the published TPM3 statistics are incompatible with the resulting bound. This is about which samples could have been compared, with no biological implication for TPM3.

### The distinction that resolves the apparent puzzle

The study reports 19 discovery cases at UCL. The following two possibilities have the **same pairwise counts** in the reported blocks, assuming an ordinary one-variable adjustment. Let S denote 16 shared observations, A the 17 in the functional item analysis, B the 17 in the lab analysis, and W the 18 in the walk analysis. Let the two 17-observation sets overlap in S.

| Proposed overlap | Number in A, B, W together | Number in A and W | Number in B and W | Size of union | Result |
|---|---:|---:|---:|---:|---|
| W includes all of A and B | 16 | 17 | 17 | 18 | Fails this check |
| W includes all B and only the common part of A | 16 | 16 | 17 | 19 | Evades this check |

An item-versus-walk sample count would distinguish these possibilities. The table does not show that either pattern occurred. Unequal transformations, missing proteins, effective degrees of freedom that do not equal n−3, additional predictors or different records across the same laboratory comparisons would also affect the argument.

## R04a | A prediction that failed

**10:23 prediction, 10:25 result.** We predicted all 40 protein–walk equations would pass if W were the union. This was a prediction of an unused property of the same table. It followed inspection of the study and earlier findings. Under the method of [P16](../../partial/), let H be the extra adjustment variable, U an arbitrary protein and Y walk distance. The lab block bounds |corr(H,U)| and |corr(H,Y)| on B.

Under R03, the centered sum of squares of H in S is at least R = 0.989329765 times its value in A at the original tolerance. Suppose W contains both A and B. Restricting W to B can remove at most the following fraction of the centered sum of squares of H.

    L = 1 − R (1 − 1/17²) = 0.01409352…

To see why, work with centered vectors on the 18 observations. Dropping one observation and recentering is an orthogonal projection away from the corresponding centered unit indicator. Two distinct such normalized indicators have inner product −1/17. The indicator for dropping from W to B has squared projection 1/17² on the indicator for dropping from W to A. Its remaining direction in A removes the observation outside S. At most a fraction 1−R of the A variation in H lies along that direction. Applying Cauchy–Schwarz to the two orthogonal contributions gives L.

For any variable measured in B and W with absolute correlation at most b with H in B, Cauchy–Schwarz on retained and added components now bounds the W correlation by

    B₀ = √[L + (1−L)b²].

Use this separately for protein U and walk Y. For each walk test let r be the published correlation, c = t / √(15 + t²) the partial correlation under the model, u = corr(H,U) and v = corr(H,Y) in W. The requirement is

    r = u v + c √(1−u²) √(1−v²).

At the lab-based ceiling on |u|, TPM3 requires |v| at least **0.50543**. The three lab–walk rows together constrain |v| to at most **0.50162**. The other 39 markers have a common allowable range from 0.49972 to 0.50162 under this relaxed test. The conflict is small but larger than the propagated rounding allowances.

## R04b | A second calculation with just nine neighboring equations

**10:26 post hoc prediction and result.** The published TPM3–walk row 1100 gives r = 0.21190816047 and t = −0.20634944960, so c = −0.05320373829. P = .83929. The clinical null test is immaterial here.

Set aside this row. In [the original workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 A:F, use only three TPM3–lab rows (42, 225, 1158), three lab–lab rows (128, 739, 1170) and three lab–walk rows (345, 572, 1047). Fit no other proteins. Parameterize each correlation with H as sin θ. Set one anchor's angle nonnegative by the global sign freedom. Subdivide its interval. On each interval solve the four incident equations for the other angles by inverse cosine, allowing an error equal to the anchor half-width plus both input allowances. Check every surviving combination against the other five equations. The absolute derivative in either angle is at most one, so half-widths give conservative endpoint errors. This procedure encloses possible values and can retain spurious solutions. It uses floating point with padding.

Once bounds U and V on the two absolute correlations in W are in hand, the largest possible r for negative c is UV + c √(1−U²) √(1−V²). Enlarge c toward zero for rounding. Relax R to 0.989324 from the 10⁻⁵ R03 check. Taking the **least restrictive** result across three choices of anchor gives the following.

| Error allowed in each local r and c | Upper limit on TPM3–walk r, rounded up | Observed r less allowance, rounded down | Incompatible? |
|---:|---:|---:|:---:|
| 10⁻⁷ | .209589 | .211908 | Yes |
| 10⁻⁶ | .209703 | .211907 | Yes |
| 10⁻⁵ | .210800 | .211898 | Yes |
| 10⁻⁴ | .223335 | .211808 | Unresolved |

At 10⁻⁷ the required loss is at least 1.699% of the covariate sum of squares. The relaxed overlap bound permits only 1.410%. This sensitivity check enlarges the local errors. It does not account for a change of model.

## R04c | Controls

**10:30.** The number of passable equations in the first check is 39 versus 24.375 in expectation if the lab-derived protein limits are assigned uniformly at random. This is a label diagnostic with no sampling P value. Even giving every protein the largest available limit fails for TPM3. Incorrectly applying the bound to the item-derived loadings instead gives 34 passes. The direction of the projection matters. The alternative 19-observation layout above does not require this bound on either set of loadings.

On 10,000 artificial 18-row matrices with both signs of correlation, the projection inequality, the individual correlation ceilings and the walk interval checks all passed. These verify the calculation under known simulated overlap. They provide no additional clinical evidence.

**Current impact 5/10** for R04a–c. High confidence in the conditional conflict, low confidence about the actual overlap. Ask for the count of distinct observations available jointly for item and walk analyses, alongside the model formula and the visit rule. **Potential 6/10** if reanalysis on identical observations changes which functional associations replicate.

## Primary evidence and replay

[Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383), inspected Table 1 p. 3, Figure 4 and Results pp. 7–8, Methods pp. 11–12 and the linked workbook. The 19 reported cases and 17 with follow-up do not directly specify these analysis populations. No individual information is needed.

Keep the sibling code described in [R03](../) and its Python environment. Run each command here with the original workbook.

    python -B walk.py jci.insight.176383.sdval.xlsx
    python -B local.py jci.insight.176383.sdval.xlsx
    python -B check.py jci.insight.176383.sdval.xlsx

See [local bounds](local.csv) and [all 40 checks with wrong-direction control](screen.csv). The marker counts do not imply independent tests.
