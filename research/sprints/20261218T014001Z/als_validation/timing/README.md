# Can an ALS score tell someone how long they have until symptoms?

**P54a–h · 18 December 2026 UTC · AI-assisted, preliminary.** The cited study reports an important association. Its large R² does not measure the accuracy of a forecast for people without symptoms. This matters for designing an analogous study of spinal and bulbar muscular atrophy (SBMA), where first cramps, weakness, functional limitations and diagnosis can be years apart.

**What to do differently.** Start with participants who have yet to reach a prespecified milestone. Record their last visit without it and their first visit with it. Preserve those who do not convert and distinguish loss to follow-up. Use a frozen score and test time-specific calibration and incremental performance against age, genotype, clinical stage and simple biomarkers. Analyze new sites separately. Case-only time regressions cannot estimate absolute conversion risk in unaffected carriers.

## P54a · Who supplies the time axis?

We inspected [Chia et al., Nature Medicine](https://doi.org/10.1038/s41591-025-03890-6), Fig. 5a/b, Extended Data Fig. 5b, the paragraphs on estimating symptom onset, Methods on SHAP and risk scores, and the [public notebook release](https://doi.org/10.5281/zenodo.18894683), notebook 03, zero-based cells 3, 42–44, 64 and 66–68. [Source details and reproducible calculations](checks.md)

| Samples included in Fig. 5a | Training | Testing | Extra NIH | UK Biobank | Total |
|---|---:|---:|---:|---:|---:|
| Presymptomatic label | 0 | 0 | 1 | 109 | 110 |
| Symptomatic label | 179 | 47 | 13 | 12 | 251 |

The reported fit pools all 361, including 179 cases from classifier training. The response is the **score**, on a scale determined by the minimum and maximum summed SHAP values in training. The predictors are time gap, collection age, sex and tube type. The direction of prediction matters.

* The notebook reports slope 4.48, P = 2.57 × 10⁻⁴⁹, R² .7389 and RMS error 14.3892 **score units**. Under its ordinary least-squares specification, age, sex and tube together account for about **.518** of score variance without the gap. Adding the gap contributes **.221**, a substantial association. Its partial R² is **.458**, the fraction of variation remaining after the other terms that the gap explains.
* Reversing that same adjusted linear association implies an in-sample RMS error of about **2.17 years** across the pooled groups. An individual conversion error in presymptomatic people is unknown. The article gives P = 1.40 × 10⁻⁴⁹, R² .74 and RMS error 14.39. Repeating the arithmetic gives 2.18 years under the same assumptions.

## P54b/e/f · What the figure adds

The plot overlays an unadjusted straight line with statistics from the adjusted fit. Tick calibration and black-line measurement in both the journal figure and the notebook give about **6.0 score units per year**. Each line reaches 50 about **3.6 years** before the plotted event and reads roughly **41–42 at five years**. The paper discusses a 50th percentile about five years before symptoms. Halfway between training extremes is not in general a percentile or a probability. The crossing describes a pooled line. Individual trajectories are unavailable.

Two independent reading checks are possible.

1. Even allowing an individual purple mark to cover a 20-pixel span in the original 975-pixel notebook figure, **at least 63 of 110** distinct presymptomatic marks have centers below 50 under the documented plotting conventions. A mark close to 50 at −5 prevents a claim that every point there is lower. The much smaller journal image is less informative.
2. The grey band around a simple regression line carries information about the distribution of the plotted times. Its width implies a pooled marginal R² around .67–.70. Across 30 edge-detection settings the response SD implied by the band is about 27.4–28.4, consistent with 28.16 from the adjusted model. Both images describe the same evidence.

## P54g/h · How strong could a simple time trend be within the 110?

Treat this as a geometry check conditional on the figure, not a measurement of the correlation. A simple regression on the 110 purple marks is a different question from the adjusted pooled regression. The marks themselves limit the first quantity.

| Allowed diameter in notebook pixels | Minimum distinct integer-year marks used¹ | Upper bound on within-group R² | With reported mean time² |
|---|---:|---:|---:|
| 14 | 84 | .692 | .645 |
| 16 | 79 | .734 | .695 |
| 18 | 75 | .751 | .717 |
| 20 | 73 | .759 | .727 |

¹ One specified color rule and scan direction. Larger diameters allow more hidden overlap. Well-separated dots are about 12–13 pixels across. The simple bound allows every other point any score whatsoever. ² Mean 6.4 years before the event, allowed to round from 6.35–6.45, range 2–14 years.

**Why an upper bound exists.** In a simple linear regression with intercept, squared correlation is unchanged when we exchange the axes. Any straight line predicting years from score must miss some of the visible purple marks. At 16 pixels they force at least 561 squared years of residual error. Even putting every unassigned year at an extreme, total squared variation cannot exceed 2,103. Thus R² ≤ 1 − 561/2,103. The [integer check](certificate.py) avoids inferring individual values. The [proof and sensitivity analysis](checks.md) explain why this works, including a second, stronger calculation with more assumptions.

The weakest setting in the table fails to exclude .74 without the mean. With the mean, all 24 color, scan and size combinations give ceilings below .728. **No lower bound on clinical performance follows.** These are neither estimates nor confidence limits. They do not constrain a multiple regression including covariates, a nonlinear fit or a prospective time-to-event model. Misstated axes, symbol conventions, sample counts, jitter or unrecognized plotting layers could invalidate the reconstruction. The main interpretation of the original regression does not require pixel analysis.

## P54c/d · What remains biologically plausible?

The paper itself distinguishes pooled from separate protein associations. In split analyses only NEFL passed its stated Bonferroni criterion. The posted NEFL slopes reverse sign, +.130 before and −.198 after. EDA2R in the presymptomatic subset has slope +.0160, SE .0126, P .204. Absence of a passing result here cannot establish absence of an early muscle response. The 17 selected proteins are linked to the development cohorts.

The UKB code uses the year in `ALS_reported_date` and approximates recruitment year by birth year plus age at recruitment. It includes a gap of −1 in the symptomatic category. The caption acknowledges whole years. The inspected files do not resolve how closely a reported date tracks first symptoms. [Horrocks et al.](https://doi.org/10.1371/journal.pone.0172639), cited by Chia, review accuracy of coded case identification. Another UKB [prospective analysis](https://doi.org/10.1002/jcsm.70405), Methods, uses first reported diagnosis for onset age. [A second study](https://doi.org/10.1111/ene.70741) uses hospital or mortality codes. No assumption of identical date definitions is warranted. [Lehrer et al.](https://pubmed.ncbi.nlm.nih.gov/42681595/) report earlier EDA2R and MYL3 differences and .77 AUC for conversion within three years in 270 UKB converters, abstract inspected only. These studies can reuse participants.

**Assessment.** P54a and h 6/10 for how researchers design or interpret timing analyses. P54b–g 5/10 as checks. High confidence in the model direction and conditional algebra, moderate in the figure constraints and low in any exact preclinical window. The smallest useful addition would be a cohort-by-stage summary giving the exact date definition, n, sums of squares and cross-products of gap, score and covariates, plus an independently evaluated conversion analysis. Direct longitudinal replication with blinded milestone adjudication could raise the timing question to 8/10.
