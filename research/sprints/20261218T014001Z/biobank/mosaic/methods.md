# Matched regressions, unknown correlations and checks

## What a second predictor can contribute

For outcome Y, let b and c be its correlations with X and M, with |b| > |c|. Let u = r(X,M). Use the same observations and an intercept in all regressions. Positive semidefiniteness requires

    bc − √[(1−b²)(1−c²)] ≤ u ≤ bc + √[(1−b²)(1−c²)].

Inside this interval the partial correlation for M is (c−bu)/√[(1−b²)(1−u²)]. Squaring the partial correlation for X gives

    r(Y,X | M)² = (b²−c²)/(1−c²) + (c−bu)² / [(1−c²)(1−u²)].

The first term is the minimum, attained when u = c/b. The sign of the X coefficient cannot reverse. Multiplying by the fraction unexplained by M gives the minimum added R² of b²−c². The weaker predictor can add zero at the very same u. The inequalities are exact for the sample correlations even without a distributional model.

For the [UK endpoints](endpoints.tsv) infer correlation magnitudes from simple regression P values. For absolute correlation r, the usual t statistic is r√[df/(1−r²)], with n−2 degrees of freedom for one predictor and n−3 for two. The nominal tests require appropriate error assumptions. The code evaluates two-sided tails by integrating powers of sine and uses bisection for the inverse. Near-perfect fits, clustered families, heterogeneous errors, robust methods and rank correlations need separate attention. [Sensitivity](sensitivity.tsv) varies n and the four-decimal rounding bins. Factors of 2 treat a displayed P as one-sided in the observed direction. The paired e-6 CAG ceilings for 5–39 observations remain below .045 and .027 if both P labels are one-sided.

The three u columns between the feasible limits mark the .05 crossing in the original direction, the zero and the .05 crossing in the opposite direction for the weaker predictor. For onset in Figure 4D at a hypothetical n = 32, a negative MI result would pass nominal .05 only for u below .202. Zero occurs at .878. A positive MI result would need u above .987 to pass .05. The precise thresholds depend on n.

## A check that changed the analysis

Write A for the slope of M on X, B for Y on X, C for Y on M and a for r(X,M) in Figure 4C. In simple regressions on common rows the ratios of standard deviations cancel, so G = AC/B = ac/b. The [initial forecast](forecasts.txt) of agreement failed. Entering all three P labels as common-row results would suggest nominal adjusted MI P ≥ .226 over the feasible central-value scenarios. **Discard this as a study inference.** Figure 3A also has a different CAG–onset label (.0010). Substituting that label into 4D would mix panels.

The [consistency checks](consistency.tsv) give worst cases over rounding endpoints. The factor digits follow A, B, C in that order. Treating all three P labels as one-sided still requires G ≥ .3932. Mixed conventions such as treating only the tests for A and C as one-sided could reconcile the slopes. There is no evidence here for that choice. The slope discrepancy alone does not identify a sample size.

For the alternative with paired 4D rows nested inside 4C, the MI-to-CAG standard deviation ratios are λ = A/a in 4C and k = (B/C)(c/b) in 4D. With n from 15–39 and all line estimates, the 4C ratio is at most .0551. The paired estimates from 4D and e-6 are all at least .0627. Respondents can differ by milestone.

Write x for the within-4D centered sum of squares of X divided by its 4C counterpart. A subset's centered sum of squares of M cannot exceed the total. Thus x ≤ (λ/k)². The independent minima of a and c/b over 3–39 observations occur at 39, giving the conservative bound (0.376647/0.430879)² ≈ .7641 even with different sample sizes.

[Examples](nested.tsv) set the sample counts to 37 and 32, x to .40 and use the main PDF line estimates with 10% trimming. Equal hypothetical means at the intersection of the fitted lines absorb the intercepts. Scale the 4C centered sum of squares of X to one. For each proposed u in 4D verify positive determinant of the three-variable correlation matrix and positive definiteness of the remaining two-variable scatter

    [[1,A],[A,λ²]] − x [[1,ku],[ku,k²]].

Scaling the M axis by 1/k gives a second necessary condition. Write t = λ/k, d = A/k = G/(c/b). The remaining scatter must satisfy

    (1−x)(t²−x) − (d−xu)² ≥ 0.

This condition still holds when means differ because the remaining scatter includes the positive semidefinite between-group contribution. If at least 15 rows remain and MI after adjustment is negative with nominal P < .05, then u ≤ .30370 and d ≥ .41197. Thus d−xu is positive. Substituting the largest t and u and smallest d separately relaxes the condition. Solving the quadratic gives x ≤ .6326. Requiring 30 remaining rows instead gives x ≤ .5568. These are conservative scenario bounds conditional on the nested model and observed slope range. They allow six-decimal rounding of G. They do not include the separate 3% slope perturbation.

The example intentionally allows five excluded observations to carry 60% of the dispersion. Uniform random inclusion of 32 of 37 would give mean x = 31/36. No missingness mechanism, exact integer repeat counts or patient records are inferred.

A constant repeat-count offset leaves correlations unchanged. If a single underlying length explains both M and Y with independent linear errors in all three measures, the observed X reliability would have to be R = bu/c with max(b²,u²) ≤ R ≤ 1. At u = .50 the example permits R = .569. At u = .15 it would require .171, below the .209 floor. The same blood assay could induce shared errors. No reliability is estimated.

## Reproduction

Run `python3 check.py` offline using the standard library. The six generated tables are checked against the saved values. Add `--write` to regenerate them. A separate SciPy check matched 2,220 inverse correlations within 10⁻¹² and 3,906 numerical minima from inverse correlation matrices within 10⁻¹¹.

To repeat the secondary extraction, obtain the [article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC4075620.1/PMC4075620.1.pdf), [Figure 4 JPEG](https://pmc-oa-opendata.s3.amazonaws.com/PMC4075620.1/NEUROLOGY2013560243FF4.jpg) and [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC4075620.1/supp_WNL.0000000000000507_Supplemental_data.docx). Run `python3 extract.py article.pdf figure4.jpg supplement.docx`. The e-6 PNG member alone is also accepted. Only that image and the caption text were needed from the supplement. Tested with Python 3.12, Pillow 13.0, PyMuPDF 2.2, NumPy 2.5.5 and SciPy 1.17. The script checks image hashes, uses tick centers and measures the long fitted lines by projecting image contrast. Its independent variant bounds pixel influence and avoids local optimization. It never identifies, counts or fits participant markers. The two exports depict the same figure. [Variation over methods](lines.tsv) measures sensitivity to extraction choices, with no statistical confidence level.

The regression line estimates were derived from Fratta et al., © 2014 American Academy of Neurology, published under a Creative Commons Attribution license. The [source ledger](sources.tsv) records the retrieved editions, including individual DOCX member hashes. No relevant correction was identified in the targeted Crossref relation fields, Europe PMC metadata or checked citing titles. Metadata can miss updates.
