# Does the association become stronger at lower fat mass?

**B09b · 18 December 2026, 07:41–07:44 UTC · AI-assisted, exploratory.** Same people and source variables as [B09a](README.md). **Impact 3/10.** A survey sensitivity for cohort designers. High confidence in the calculations, little confidence in any estimate transferred to SBMA. Potential 5/10 with direct validation in an independently recruited, low-lean-mass group.

After seeing a steeper linear slope in one US survey category, we predicted stronger negative contrasts at lower fat but instability at low lean mass. A gap of −2.6 ng/mL persisting in both cycle halves and flexible fits would weaken the conclusion that the external calibration accounts for only part of the *magnitude*.

For the same shift from 18.17 to 21.32 kg of fat, results depend on which body composition the model holds constant. These are conditional associations in ng/mL, holding the original adjustment terms fixed.

| Unweighted model | All 2,322 men | 403 in NHANES non-Hispanic Asian category |
|---|---:|---:|
| Linear | −0.73 | −1.62 |
| Log fat | −0.86 | −1.66 |
| Piecewise linear | −0.93 | −1.69 |
| Quadratic and interaction, ALST 24 kg | −0.79 | −1.91 |
| Same model, ALST 16.21 kg | −0.59 | −1.07 |

In the last row the subgroup interval is −2.26 to +0.12. The lower ALST value is the midpoint of the two study group means. Few people resemble either profile. In a single pooled linear model allowing a different association with fat in that category, the **difference** in the predicted contrasts is −0.75 (−1.23 to −0.26). With a piecewise linear curve, the corresponding estimate is −0.83 (−2.06 to +0.40). A common linear slope within categories may obscure differences in the range of fat.

The subgroup linear estimates were **−1.11 and −1.93** in 2011–14 and 2015–18 respectively. Adding supplement and activity terms gave −0.67 and −1.90. Across the 40 full-period pooled specifications, point estimates ranged from −1.06 to −0.45. Only three subgroup point estimates reached −2.6 or lower. All three used examination weights, the later period and **24 kg** of ALST. A stable full-gap finding did not emerge. The alternatives are highly correlated sensitivity analyses with varying precision. This exercise does not establish biological differences between populations.

## Complete grid and checks

Run `python -B src/curves.py` as for [the primary calculation](README.md#sources-calculation-and-rerun). [Code](src/curves.py) · [All 360 contrasts](results/curves.csv). All results are retained and nominal p-values are unadjusted. Two linear coefficients are checked against the previous script.

* Three survey windows, two weighting choices, four adjustment sets (omit examination half-year, primary, plus supplement terms, plus activity), four curve forms yielding five contrasts. Piecewise knots at 15, 25 and 35 kg. An identically zero outer column triggered a rank check. Removing only such zero columns leaves the target contrast unchanged. The last form includes fat, fat squared and fat × ALST as well as the main ALST term.
* Three targets. `pooled` and `subset` are separate fits. `diff` is a joint model with category indicators and interactions between the selected category and the fat terms, holding nuisance slopes common. The coefficient contrast is the difference vs other categories under those shared-slope assumptions. It need not equal the difference of two separately fitted slopes.
* The contrast is also computed as a linear combination of outcomes. For contrast weights v, `weight_dispersion` is (Σ|v|)² / Σv². This is a concentration diagnostic only. The design-based intervals and sample limitations are as in B09a.
