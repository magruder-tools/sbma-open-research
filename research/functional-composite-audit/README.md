# Clinical composite outcome consistency audit

SBMA Open Research · December 2026

## CO-17 — Functional composite longitudinal summaries imply a smaller analysis denominator

**Status: aggregate consistency audit conditional on conventional standard-error, standardized-response-mean and rounding definitions; clarification outstanding.**

> [!IMPORTANT]
> **Review · 17 December 2026**
>
> The actual paired sample sizes are unknown. [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581920/#Tab2) labels both visits with 54. The value 49 below comes from treating the printed summaries as continuous and assuming conventional formulas. For example, if 49 people each contributed an integer ALSFRS-R change with equal weight, rounding their mean to −0.74 would require an integer sum between −36.505 and −36.015. None exists. Check scoring, weighting, imputation and endpoint-specific denominators before interpreting the result. [Review note](../review-notes.md#co-17)

Inagaki et al. (2022) developed the SBMA functional composite (SBMAFC), combining quantitative measurements from several physical-function domains. The study enrolled 97 people with SBMA; 54 reached the 48-week follow-up, after 43 entered other interventional studies. Table 2 gives baseline and 48-week column headers of 54 and reports mean changes, their standard errors (SE), and standardized response means (SRMs). These are sufficient to check several internal arithmetic identities without patient-level data.

### Main finding: all eight rows are inconsistent with a simple 54-person calculation

For a mean within-person change `m` and its ordinary sample standard deviation `s`, the standard error is `SE = s / sqrt(n)`. A directionless SRM is `abs(m) / s`. Consequently,

`n = [abs(m) / (SE × SRM)]²`.

Apply this identity to each row's printed mean change, SE and SRM. To avoid false discrepancies from rounding, allow every input to vary by half of its last displayed decimal unit, including both tie boundaries. The minimum and maximum of the implied n expression occur at the appropriate interval corners because its three terms are positive. The following intervals are therefore conservative. They are arithmetic compatibility regions, **not statistical confidence intervals**.

| Measurement | Implied n using printed values | Compatible integer n allowing ordinary rounding |
|---|---:|---|
| Tongue pressure | 49.79 | 48–51 |
| Grip power | 47.67 | 46–50 |
| Peak expiratory flow % | 49.93 | 49–51 |
| Timed walking speed | 47.06 | 44–51 |
| Forced vital capacity % | 48.87 | 48–50 |
| SBMAFC | 48.69 | 49 |
| SBMA functional rating scale (SBMAFRS) | 49.61 | 49–51 |
| Revised ALS functional rating scale (ALSFRS-R) | 49.85 | 48–52 |

None of the eight rows permits an effective n of 54 under these assumptions. **49 is the only integer simultaneously compatible with all eight rows.** In particular, the composite's more precisely printed values constrain its implied n to approximately 48.265–49.119. With n=54 and the displayed mean and SE, its SRM would instead be approximately 0.4303, versus the printed 0.4532.

This is not evidence that five specified participants were excluded, nor proof that an error occurred. Complete-case filtering, different denominators, use of a model-based or weighted SE, or a different SD definition could account for the discrepancy. The study explicitly documents loss to follow-up, but Table 2 does not identify 49 as its paired analysis denominator. Reporting the exact paired n and computation method per endpoint would resolve the check.

### Secondary finding: the tongue-pressure change is not identified by the printed marginal means

If the baseline and follow-up means use exactly the same equally weighted paired participants, then mean within-person change must equal follow-up mean minus baseline mean. For tongue pressure, the printed means of 18.8 and 17.9 kPa imply a difference of −0.90 kPa. Allowing both marginal means ordinary one-decimal rounding yields a conservative interval of −1.000 through −0.800 kPa. The reported mean change of −0.57 kPa allows an interval of −0.575 through −0.565 kPa. These intervals are disjoint. The remaining seven rows pass this conservative marginal-mean check.

Different marginal and paired observation sets, weighting or another change estimator could reconcile this. Do not infer a correction to the clinical outcome.

**Open check · 17 December 2026**

An earlier project reading suggested 18.4 kPa in [Supplementary Table 1](https://pmc.ncbi.nlm.nih.gov/articles/instance/9581920/bin/41598_2022_22322_MOESM1_ESM.pdf). The supplement could not be reopened for this update. Check the value and population before using it. If 18.4 and 17.9 were the appropriate rounded means, their difference could accommodate −0.57 kPa. We retain the 18.8 printed in [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581920/#Tab2) in the original input.

There is a separate check using Table 2 alone. If the same people contributed both visits with equal weights and ordinary sample SDs, the SD of paired changes must be at least the absolute difference of the two marginal SDs. This follows because the correlation cannot exceed one. Allowing rounding, the printed 7.2 and 3.4 imply a lower bound of 7.15 − 3.45 = 3.70 kPa. The printed change and SRM under the conventional formula imply at most 0.575 / 0.16825 ≈ 3.42 kPa. Check the observation sets, estimators and reporting conventions before interpreting the difference. The [review verifier](../methods/verify_review.py) shows the arithmetic.

### Interpretation of responsiveness

The paper reports SBMAFC SRM 0.4532, larger than SBMAFRS (0.3593) and ALSFRS-R (0.3176). This rank of the three total measures survives even if conventional SE and a common n=54 are used instead: the corresponding central implied SRMs are 0.4303, 0.3444 and 0.3052. Thus the arithmetic discrepancy does not, by itself, invalidate the reported **relative** ordering of those three measures.

The individual timed-walking component, however, has a reported SRM of 0.4956, greater than the composite's 0.4532. In a simple equal-variance, equal-allocation two-arm design comparing equal fractional slowing of each endpoint's natural-history change, required sample size is proportional to 1/SRM². Under that hypothetical model, the composite requires approximately 63% of the sample size for SBMAFRS, 49% for ALSFRS-R, but 120% for the individual walking speed measure. These ratios are illustrative only. Effects may differ substantially among endpoints, and the walking measure may lack applicability to nonambulatory people. A composite can represent multiple patient-important domains even if its observed responsiveness is lower than that of one component. The source's sample-size comparison was explicitly between the three total measures, not all individual components. This analysis is not a proposed replacement endpoint or a clinical recommendation.

A related parameter traceability issue: the report's healthy-control Table 1 prints FVC SD 11.1 percentage points, but the score formula in the Results uses 11.8 as the FVC standardizing denominator. Ordinary one-decimal rounding cannot reconcile 11.1 and 11.8. If these numbers refer to different subsets or different calculations, their definitions should be specified; if not, the actual formula used in calculating the published outcomes should be confirmed. No substituted formula is proposed here.

### Research value and next independent verification

An exact outcome analysis denominator is important for interpreting precision and for independent trial-design work. A future aggregate release could provide endpoint-wise paired counts, the raw SD of individual changes, ordinary vs model-based SE definitions, whether all endpoint marginal means use comparable sets, the cross-endpoint change covariance, and confirmation of the implemented FVC coefficient. Recalculate the SRMs and composite reliability from that information before comparing responsiveness or planning a study.

Scope is limited to a discrepancy check of published aggregate numbers from one selected study. It does not establish any superiority or inferiority of a treatment, validity for particular patients, clinical importance of these score changes, or independent validation of the composite.

### Reproduction

This directory contains the eight numeric input rows transcribed from the source's Table 2, a standard-library Python script and exact rounded compatibility output. Run:

```sh
python analysis.py
```

The script regenerates `results.csv` and prints the common compatible denominator, marginal-mean inconsistency and illustrative design ratios. All calculations are conditional on the stated assumptions.

Source: [Inagaki et al., Scientific Reports 12, 17443 (2022)](https://doi.org/10.1038/s41598-022-22322-w), [open PMC full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581920/), [publisher PDF Table 2, p. 5](https://www.nature.com/articles/s41598-022-22322-w.pdf#page=5), [Table 1, p. 3](https://www.nature.com/articles/s41598-022-22322-w.pdf#page=3), [Results formula, p. 4](https://www.nature.com/articles/s41598-022-22322-w.pdf#page=4). See also Methods: statistical analysis, Fig. 1: cohort flow, Fig. 3: sample-size comparison.
