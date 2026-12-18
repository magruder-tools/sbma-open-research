# R05 | Can the missing functional assessment explain the EDA2R sign reversal?

AI-assisted, preliminary · 18 December 2026 UTC · Aggregate statistical constraints, one discovery study · [P01–04](../../traits/) · [P10 and P16](../../partial/) · [R03](../) · [Failed walk-test prediction](../walk/)

**Under a specific common-subset model, no.** The UCL result would stay positive even on the 16 observations shared with the functional-item analysis. Its Pearson correlation would have to exceed **+0.55**, and the partial correlation adjusting for the same extra variable would have to exceed **+0.45**. NIH reported **−0.721**. This narrows one explanation for the discrepancy. It does not validate either marker, give a population effect, or exclude an influential observation elsewhere.

The practical test is small. Report the counts of observations and distinct people shared across the three blocks below. On the intersection report the raw and adjusted correlations with creatinine, their visit definition, and the range of estimates when omitting one person at a time. Investigators can do this without releasing individual measurements.

## Why this question arises

In [Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383), UCL has 19 discovery cases and NIH has 15. In the [original supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 row 67, UCL EDA2R–creatinine r = +0.717974702. The t statistic implies a partial correlation of +0.69058 in the [one-variable model](../../partial/). At NIH, row 58, r = −0.72081 and t behaves like the ordinary unadjusted Pearson statistic. Site, specimen, selection, timing, small samples, transformations and the analysis itself may matter.

The following assumptions are **essential**.

* The UCL r values are ordinary unweighted Pearson correlations. The t statistics are for adding the tested predictor with an intercept and one covariate H. H and the other variables retain the same coding on shared observations.
* The 17-observation protein–item block A and 17-observation protein–lab block B both contain the same 16 observations S used in lab–item tests. The lab pairs are measured in B. In particular, the relevant proteins, creatinine and ALT all follow this layout.
* The 14 functional items are scored 0–4. [R03](../) bounds the fraction of H variation in A retained in S by at least .989324. It fixes the relative signs of the fitted H correlations in A and S. The direction in B remains entirely free. H itself may be continuous.
* **No assumption about the walk-test data enters this proof.** The layout rejected in [R04](../walk/) imposed an additional condition. Testing a subset of 16 within a 17-observation lab block remains meaningful if the walk and item sets together span 19 observations.

No original patient data were available. The 16-observation coefficients below are bounded, not observed. These are logical constraints under the model, without sampling intervals.

## R05a | Why one arbitrary omission is a different problem

**10:27 observation and forecast.** Write S(X) for the centered sum of squares. Removing one observation subtracts a rank-one term from the centered sum-of-products matrix. Define x and y as the square roots of the fractions of S(X) and S(Y) lost, and write F(x) = √(1−x²). If r is the larger-set correlation and q the restricted one, then

    r = q F(x) F(y) ± x y.

To take r = +.717974702 to q ≤ 0, each measure would need to lose at least r² = 51.5% of its centered sum of squares, and one at least r = 71.8%. It is possible in general. For example, an artificial model with equal fractional losses of (.718 + .721)/(1 + .721) = .83614 and a positive rank-one contribution can move between −.721 and +.718. One can always append such a rank-one component to two centered vectors with the specified initial correlation. This example is hypothetical.

We predicted that the other lab rows would limit the losses enough to rule out a reversal **on S**. The first result at 10:29 gave a lower limit of +.443 using a loose bound on the TPM3 association. A subsequent 40-marker screen and a shorter direct proof strengthen it below.

## R05b–c | A direct proof using conservative constants

**10:29–10:33.** Choose the direction of H on S and B separately so its creatinine correlation is positive. Orient A consistently with S, using [R03](../). In that convention, [P16](../../partial/) and the inspected workbook imply the following inequalities, rounded outward.

| H correlation or observed r | Bound used | Source or check |
|---|---:|---|
| H with creatinine in B | .278 to .2784 | 120 protein–lab cells, P16 |
| H with creatinine in S | .3463 to .3464 | 42 lab–item cells, P16 |
| Absolute H with ALT in B, S | >.159 and <.036 | Same two blocks |
| H with TPM3 in A, B | >.5373 and >.4865 | 560 protein–item and 120 protein–lab cells |
| Absolute ALT with creatinine in B | <.023 | Rows 1170 and 1171 |
| TPM3 with creatinine in B | <.1592 | Row 1158 |
| EDA2R with creatinine in B | >.7179 | Row 67 |

Let s, x, z and y be square roots of the fractions of centered variation lost from B to S for H, creatinine, ALT and TPM3, respectively. The proof searches implications of possible changes in aggregate variation. No individual's measurement or sign is required.

**Goal.** Assume x ≥ .552 and derive a contradiction for each relative orientation of H. Write b and c for its creatinine correlations in B and S, respectively.

### Same direction

The H–ALT update and Cauchy–Schwarz give .159² < s² + (1−s²) .036², hence s > .154. Also sz > .159 − .036 = .123. The creatinine update must have the plus sign because the minus version cannot reach .278 when x ≥ .552.

    b = c F(s) F(x) + s x.

If s ≤ .279, then z > .123/.279. Since the absolute ALT–creatinine correlation is below .023, xz − F(x)F(z) < .023. This gives asin x + asin z < acos(−.023). This forces x < .91.

The right side with c lowered to .346 is concave in each argument separately. A minimum over a rectangle is attained at a corner. On .154 ≤ s ≤ .279 and .552 ≤ x ≤ .91 the minimum is above .28188. On .279 ≤ s ≤ 1 and .552 ≤ x ≤ 1 it is .279. Both exceed .2784.

### Opposite directions

In a common physical orientation of H, its association with creatinine would have to reverse. The update therefore requires

    b = s x − c F(s) F(x).

At s = .8108 and x = .552 even c = .3464 would give b > .27849. The right side increases with s and x, so s < .8108.

The H–TPM3 correlation in S must be positive in the S convention, since the H loss on restriction from A to S is too small to reverse .5373. Its magnitude p satisfies .5373² < .010676 + .989324 p² by Cauchy–Schwarz, giving p > .53. The same reversal requirement for TPM3 now implies

    .4865 < s y − p F(s) F(y).

Even at s = .8108, y = .8191 and p = .53 the right side is below .48617, so y > .8191.

The TPM3 and creatinine contributions to their mutual correlation from the extra direction must have the same sign, since both would reverse against H. On S, positive semidefiniteness gives corr(TPM3, creatinine) ≥ pc − F(p) F(c) > −.612. Thus their correlation on B must exceed

    .552 × .8191 − .612 F(.552) F(.8191) > .15940.

The observed value is below .1592. This excludes the second orientation. These two orientations exhaust the global sign freedom.

### Translate the cap to EDA2R

Since x < .552 < .7179, the correlation on S is positive. For any EDA2R loss fraction, Cauchy–Schwarz applied to the update gives r² ≤ x² + (1−x²)q². Hence

    q > √[(.7179² − .552²) / (1 − .552²)] > .55045.

Projecting out H is another removal of one direction. Apply the same inequality with the creatinine–H bound .3464 in place of .552. The **partial correlation on S exceeds .45603**. Neither limit is a point estimate, and no claim is made about statistical significance.

## R05d | Counterchecks, including the other 39 proteins

**10:32–10:33, post hoc.** [The numerical screen](screen.py) subdivides the potential H loss angle for the same-direction check and uses monotonicity for the opposite-direction check. It can use any protein with sufficiently informative correlations in A and B. Of 40 screened, 33 qualify. TPM3 gives the strongest restriction and KLHL41 a similar one. Each is a constraint on the same creatinine dispersion, with no independent discovery claim. Removing TPM3 from this particular restriction still limits x to .556 using KLHL41, conditional on the upstream fitted directions. Only TPM3 is needed for the short proof.

| Extra error allowed in derived input correlations | Assumed floor for H retention from A | Raw lower limit | Adjusted lower limit |
|---:|---:|---:|---:|
| None beyond P16 allowances | .989324 | .551 | .456 |
| .001 | .985 | .545 | .448 |
| .005 | .980 | .526 | .419 |
| .010 | .970 | .499 | .375 |
| .020 | .950 | No positive limit here | No positive limit here |

Each displayed lower limit is rounded down. Extra errors are scenarios applied to input correlations **after** the P16 and R03 calculations, keeping their relative orientation. They do not establish that re-estimating the entire model under looser precision would agree. [The short proof](verify.py) uses rounded directional bounds. It separately checks update identities, signs and the correlation inequalities on 50,000 unrelated synthetic matrices. It never generates or recovers study records.

**Impact 6/10 today** for R05a–d. High confidence in the conditional inequalities, moderate in the nested-sample interpretation and low in any biological account of the site difference. For an assay or replication team, this moves the priority from one particular missing functional test toward a common visit definition, independent estimates and assessment of influence across all participants. **Potential 7/10** if site-level reanalysis verifies the nesting and identifies a repeatable reason for the sign difference. One wrongly shared block, a transformation change or a different effective model could invalidate the stronger bounds. Small discovery cohorts can give very different results even when analyzed identically.

## Sources and replay

Inspected the article linked above, Table 1 p. 3, Figure 4 pp. 7–8, Methods pp. 11–12 and the linked workbook, Fig4 A2:F1222. [P16](../../partial/) and [R03](../) give the earlier calculation choices, coding source, limitations and environment. Keep the adjacent folders they require. With the original workbook, run

    python -B screen.py jci.insight.176383.sdval.xlsx
    python -B verify.py jci.insight.176383.sdval.xlsx

[Bounds and sensitivity](bounds.csv) use −1 when no positive lower bound was obtained. [Marker checks](controls.csv) are upper bounds from the opposite-orientation contradiction, not estimates of actual loss fractions. Disclosed results are study-level comparisons.
