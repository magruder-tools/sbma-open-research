# What would it take for seven NIH imaging samples to have detectable RGMA?

AI-assisted preliminary analysis · 18 December 2026 UTC · [P14 detection counts](../) · [R09 Pearson sensitivity](../pearson/) · [P05 model checks](../../protein-age/)

**Obtain the detection report before designing a quantitative replication.** In the proposed NIH sample of 14, a method that keeps just two distinct readings above a common floor cannot pass a 40-test exact Spearman threshold. Three can, but only at a perfect extreme if the outcomes have no ties. To have even seven detectable cases among all 15, the detection flags would need to depart substantially from the order of measured abundance. These are design checks. The reported inverse correlation is Pearson, and values below a detection limit may carry real signal.

**Sources inspected.** [Tebbenkamp et al. 2024](https://insight.jci.org/articles/view/176383), Table 1 and Methods pp. 11–12, [workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) Fig4 row 40 and Fig2 B.D+Fig3 A:H rows 65, 27, 86, [Supplemental Figure 2](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf#page=2), blue curves. The [320 NIH tests](../../traits/) imply 14 imaging pairs and 15 laboratory pairs under the ordinary Pearson test. Counts by disease and imaging status above the limit were unavailable. The study describes a report available on request and technical controls on each plate. The number of distinct detection rules is unknown.

## R01a–b | Exact rank tests

**Forecast 02:14, refined 10:57 following P14 and R09, result 10:58.** Give n−k low results one common rank and let k distinct results rank higher. Use the nonrandomized two-sided permutation P based on the fraction with at least the observed absolute Spearman correlation. Permute observations under exchangeability, respecting ties. This is an illustration for one observation per participant, with no covariates. The 40-protein MRI family and all 320 NIH associations give illustrative Bonferroni cutoffs .00125 and .00015625. We do not propose these as the sole appropriate testing families.

| k of 14 high | Arrangements | Highest absolute ρ with untied MRI | Best P | Arrangements passing .05/40 | Passing .05/320 |
|---:|---:|---:|---:|---:|---:|
| 1 | 14 | .4472 | .14286 | 0 | 0 |
| 2 | 182 | .6094 | .01099 | 0 | 0 |
| 3 | 2,184 | .7187 | .000916 | 2 | 0 |
| 4 | 24,024 | .7983 | .0000833 | 28 | 2 |

With no outcome ties, the extremum is √[1 − ((n−k)³−(n−k))/(n³−n)]. Ordering the ranks identically maximizes the correlation. Averaging ranks inside the low group removes its within-group sum of squares. Two of n!/(n−k)! arrangements attain either absolute extreme, one in each direction. If the high readings are also collapsed to one level, use n choose k instead. Four high still fail .05/40 under that binary reading, while five can pass. The [published Pearson result](../pearson/), r = −.80345 with P = .0005371, need not obey any Spearman ceiling.

Ties in the MRI outcome can increase maximal correlation, even to one. Count all 2¹³−1 possible nonconstant ordered patterns of ties among 14 ranks. Each gap between successive ranks may be open or closed. With two distinct high readings, even a unique extreme has P = 1/182. With three, 4,928 patterns can pass .05/40 in some arrangement and none can pass .05/320. These counts are **not probabilities** of success. The two tails can differ when the outcome ranks are asymmetric. The forecast holds on P14's primary axes and fails in a narrow case on the alternative axes.

**Impact 5/10**, high confidence in the arithmetic, conditional relevance. In a small imaging study, test how many distinguishable levels are feasible before deciding on a rank sensitivity analysis. Potential 6/10 if a direct precision study shows which low values can actually be distinguished.

## R02a–c | Flags required to depart from a common threshold

**Forecast 02:14 and 10:57, results 10:59.** The NIH workbook gives 16/30 RGMA readings above the detection limit. AUC .938 corresponds to 211/225 pairs with lower readings in cases. Apply the two axis interpretations in P14. Assume identical specimens, a common abundance scale, no cross-group ties and an unweighted empirical ROC. **Allow the actual thresholds to differ.** Consider q detectable cases out of 15. Seven is necessary, though insufficient, for half of 14 with scans to be detectable.

| q | Flags changed from top 16 | Disagreements with best single threshold of any size | Inverted high–low pairs | Lower bound using AUC alone |
|---:|---:|---:|---:|---:|
| 6 | 8 / 6 | 5 / 4 | 20 / 19 | 16 |
| 7 | 10 / 8 | 6 / 5 | 31 / 30 | 28 |
| 8 | 12 / 10 | 7 / 6 | 44 / 42 | 42 |

Entries are minima on primary / swapped axes. For each group separately, flag its highest values until its count is met. Moving any flag upward cannot increase disagreement with any common threshold or the number of inverted pairs. An inversion means a flagged reading is lower than an unflagged one. For RGMA there must be u = q−1 controls below the limit. Of the q u pairs between flagged cases and unflagged controls, only 14 can run against the overall direction of the case–control difference. This proves the area-only bound. The empirical ordering tightens it. A flag change describes distance from a hypothetical classification. It implies no error by the laboratory.

## R02d | A lower bound on the span of detection limits

Use the ordinary two-group interpretation of the NIH columns supported by [P05](../../protein-age/). Write Δ for control minus case mean and s for its SE. At RGMA, Δ = .999487 and s = .169713 log₂ units. The pooled within-group sum of squares is 210 s². Let W be the largest minus smallest effective detection threshold on this same scale. Without any group-specific variance assumptions beyond that sum of squares, the mean of the q flagged cases and the u unflagged controls imply

    W ≥ Δ − √(210 s²) √(1/q + 1/u − 2/15).

This follows from Cauchy–Schwarz on the two centered group-selection contrasts. The span must cover any positive gap between the mean of the unflagged controls and the mean of the flagged cases.

| Protein | Cases above | Mean and SE only | Also using published order, primary / swapped |
|---|---:|---:|---:|
| RGMA | 6 | 0 | 0 / 0 |
| RGMA | 7 | 0 | .2011 / .1170 |
| RGMA | 8 | .0974 | .3553 / .2592 |
| ART3 | 6 | .1539 | .2577 / .2577 |
| ART3 | 7 | .3321 | .5338 / .5338 |
| MSTN | 7 | 0 | 0 / 0 |

All values are lower bounds rounded down in log₂ units. Zero means this check imposes no positive minimum. MSTN has 19/30 high readings, so u = q−4 there. The order strengthens the bound at seven RGMA cases as forecast. **It depends strongly on the model.** Increasing the within-group SD by 10% with the same Δ gives just .0219 / 0 at seven. Different normalization, covariate adjustment, outcomes or specimens can invalidate these links. The result describes an effective threshold on the assay output scale. It is not an estimate of instrument drift.

**Order calculation.** Let x be the centered vector of increasing measurements with norm R = √(210 s² + 7.5 Δ²), and w the vector with +1 on controls, −1 on cases. Let i locate the qth highest case and j the uth lowest control. Some flagged case must lie at or below xᵢ and some unflagged control at or above xⱼ. Thus W ≥ xⱼ − xᵢ. With v = w − λ(eⱼ − eᵢ) at any λ > 0,

    15 Δ − λ W ≤ v · x ≤ R ‖P(v)‖.

P projects coefficients onto nondecreasing sequences by pooling adjacent violators. The residual v−P(v) has nonnegative prefix sums and zero total, hence nonpositive dot product with any nondecreasing x. Cauchy–Schwarz gives the rest. Search λ for a useful lower bound. Every certificate stands on its own, with no claim of optimality. The script verifies prefix sums using rational arithmetic. At q = 7 on primary axes, λ = 3.3620 and ‖P(v)‖² = (4,540,704,400/3)/10⁸.

**Impact 5/10** for R02a–d. High confidence in conditional arithmetic, moderate in the ROC interpretation and low in the exact span in this study. **Potential 6/10** for assay selection. Request counts by group and among the 14, the actual range of plate limits on the scale used for ranking and the handling of low values. A substantial spread could make the one-threshold analysis irrelevant. Measure low-range repeatability directly.

### Checks and replay

Use Python 3.12, numpy 2.5.5, scipy 1.17.0, openpyxl 3.1.5 and [P14's image dependencies](../). Keep the parent script in place and supply the two original files linked above.

    python -B exact.py
    python -B shifts.py data.xlsx supp.pdf
    python -B validate.py data.xlsx supp.pdf

At 11:04 direct enumeration of 19,494,580 assignments with 1–3 high observations agreed with the tied-outcome counts. The optimal flag rule matched all 1,750 group-count problems for four artificial cases and four controls. Reversing and relabeling the empirical order and using SciPy isotonic regression instead of the local algorithm gave agreement within 1.3 × 10⁻¹⁰ at all 420 nontrivial projection checks. This tests the computations, without adding new clinical evidence.

[Attainable tests](attainable.csv) · [Outcome ties](tie_patterns.csv) · [Flag minima](flags.csv) · [Limit spans and variance sensitivity](limits.csv) · [Checks](verification.csv)
