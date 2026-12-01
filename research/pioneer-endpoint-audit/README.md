# PIONEER KD endpoint precision audit

## TE-11 — How much precision did the public PIONEER KD results provide?

**Status: Exploratory public aggregate-data reconstruction; 1 December 2026.**
**Trial:** PIONEER KD (NCT06411912; EU 2023-507128-22-00).  
**Research question:** Did the negative trial also establish that a substantial treatment effect on lean muscle volume was implausible, and what estimates can be recovered from the publicly posted summaries?

Sources: [ClinicalTrials.gov results](https://clinicaltrials.gov/study/NCT06411912?tab=results), [official registry JSON](https://clinicaltrials.gov/api/v2/studies/NCT06411912), [study protocol pp. 54–55](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=54), [EU technical summary pp. 8, 10](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download).

### Summary

The sponsor's final EU report found no statistically significant primary MRI efficacy result. An exploratory reconstruction of the US registry’s arm-specific final-visit changes also finds no evidence of a favorable treatment difference. The unadjusted confidence intervals nevertheless remain wide. An additional linear contrast tests the precision of a **50% reduction in mean final-visit total LMV loss**, a benchmark analogous to (but not identical to) the protocol’s 50% reduction in the modeled decline over 48 weeks. The contrast's nominal 95% interval just includes zero. This is a useful negative-trial reporting lesson: publish adjusted estimates and intervals alongside p-values, rather than relying on significance tests alone.

This calculation **does not reverse the negative trial or establish efficacy, clinical benefit, or a rationale for using NIDO-361**. It identifies an estimand and reporting gap relevant to the interpretation and planning of future trials.

### Sources and methods

The source is the official sponsor-reported ClinicalTrials.gov results JSON for [NCT06411912](https://clinicaltrials.gov/study/NCT06411912?tab=results), first posted 3 March 2026 ([API record](https://clinicaltrials.gov/api/v2/studies/NCT06411912)). The previously archived 29 November 2026 API response is the direct input; its SHA-256 is `a881a4335f338b68cef4ddd97a2c4e3c1ddced35295707a527f3c8e0d5874870`. The exact six arm-pair cells, denominators, baseline means and zero-based JSON locators are in [source_values.csv](source_values.csv). Path: `resultsSection.outcomeMeasuresModule.outcomeMeasures[i].classes[j]`; denominators and displayed mean/SD are class-specific, and group IDs OG000/OG001 denote placebo/NIDO-361 respectively. MRI class indices 2 and 5 are last visit (days 360–374); functional classes are day 360. The registry labels the LMV unit cm³; the project has previously flagged that the reported numerical scale needs confirmation. Results therefore retain **native registry units**, not an inferred physical-unit conversion.

The [protocol v11, 24 March 2025, §9.2.2.1, p. 54 and §9.5, p. 55](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=54) specifies repeated-measures mixed-effects analysis with model-estimated arm contrasts and 95% intervals. Its sample-size section estimates 80% power to detect a 50% slowing of whole-body LMV decline over 48 weeks under its modeled assumptions, informed by an earlier 26-participant dataset. This design assumption is not an observed treatment effect or a clinical meaningfulness threshold. The prior source audit of the [EU technical summary pp. 8 and 10](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download) established adjusted primary p=.6622 (thigh) and .3832 (total); the separately reported sensitivity analyses gave p=.6622 and .5725. The EU summary was not newly retrieved in this analysis; those official p-values are retained from the existing source audit. The project has not located the corresponding adjusted effect sizes and intervals.

For each exact class denominator, define the active and placebo mean changes as A and P, sample standard deviations as sA and sP, and counts as nA and nP. The contrast is D = A − cP, with c=1 for the raw mean difference or c=0.5 for the half-placebo benchmark. Its estimated sampling variance is sA²/nA + c²sP²/nP, with Welch–Satterthwaite degrees of freedom; nominal two-sided 95% confidence intervals use the corresponding t distribution. The half-placebo test correctly propagates uncertainty in **both** group means, instead of treating the estimated placebo decline as known without error. All intervals are post hoc, unadjusted, conditional on the observed endpoint records, and marginal rather than multiplicity-adjusted.

### Results

#### Final-visit MRI and functional measures

| Measure | Placebo n, mean change (SD) | Active n, mean change (SD) | Active minus placebo (nominal 95% CI) |
| --- | ---: | ---: | ---: |
| Thigh LMV | 25, −0.1363 (0.1648) | 26, −0.1511 (0.2453) | −0.0148 (−0.1323, +0.1027) |
| Total LMV | 25, −0.3120 (0.4020) | 26, −0.4147 (0.6160) | −0.1027 (−0.3953, +0.1899) |
| m-SBMAFRS, points | 26, +1.2 (1.88) | 27, +0.1 (2.01) | −1.10 (−2.17, −0.03) |
| 2-minute walk, m | 25, −1.8 (13.45) | 27, +3.3 (14.52) | +5.10 (−2.69, +12.89) |
| 6-minute walk, m | 25, −4.6 (38.90) | 27, +8.9 (41.61) | +13.50 (−8.93, +35.93) |
| Timed Up and Go, s | 26, −0.179 (1.8053) | 27, +0.126 (3.4572) | +0.305 (−1.219, +1.829) |

Both MRI point estimates favor placebo (more volume loss in the active arm); neither raw MRI difference is statistically distinguishable from zero. Functional point estimates are mixed: higher walking distance changes favor the active arm, while modified functional scale and Timed Up and Go changes favor placebo. These four mobility/function rows provide descriptive context; grip strength and actigraphy were outside this bounded question. The m-SBMAFRS difference is nominally nonzero using printed values (p=.04468), but conventional rounding of its one-decimal means and two-decimal SDs changes the nominal p-value across input corners from .02871 to .06773. That is **not** a robust adjusted harm claim. Baseline group means differ (e.g., six-minute walk 363.3 m placebo and 314.2 m active); a change-score comparison is not a replacement for baseline-adjusted repeated-measures analysis.

#### An illustrative 50% slowing benchmark

The placebo mean final-visit change was negative for both MRI measures. With D = A − 0.5P, zero denotes active decline exactly half the placebo decline; positive values denote better preservation, given negative placebo decline. This yields:

| Measure | Active minus half placebo | Nominal 95% CI | Nominal two-sided p |
| --- | ---: | ---: | ---: |
| Thigh LMV | −0.08295 | −0.18669 to +0.02079 | .11304 |
| Total LMV | −0.25870 | −0.51856 to +0.00116 | .05097 |

The final-visit total LMV interval almost excludes the illustrative half-loss benchmark, but its upper bound is slightly above zero; rounding each of the four input means/SDs to the displayed four decimals changes the upper bound only to a range of +0.001064 to +0.001258 across the 16 rounding corners. This **does not** establish that the sponsor’s planned 48-week model lacked power or that its confidence interval would include the same effect. The fixed final-visit summary, the protocol’s repeated-measures slope, and their analysis populations/estimands differ. A full time-course model and its intervals are needed.

### What is new relative to the initial public research snapshot?

- Already reported: negative adjusted MRI primary efficacy results; descriptive registry arm changes; placebo-arm change responsiveness and overlap bounds for MRI and walking (v0.1.0 CO-02/03). Protocol target and missing adjusted intervals were already noted.
- New: the exact six between-arm marginal contrasts with 95% intervals, the uncertainty-propagating half-placebo LMV contrast and rounding sensitivity, and a quantitative demonstration that the **analogous final-visit** 50% benchmark falls narrowly within the nominal total-LMV interval.
- New reporting request for future analyses: disclose estimated treatment-by-time MRI contrasts (and covariance or standard errors) with units, visit-specific n, confidence intervals and the exact model specification; indicate whether the protocol-target magnitude lies within the interval on its own estimand. This would clarify interpretation of an already-negative trial and help calibrate estimates and uncertainty from future SBMA studies.

### Reproduce and verify

Run `python analysis.py` with Python 3/SciPy (verified with SciPy 1.17.0). The script reads [source_values.csv](source_values.csv) and writes [results.csv](results.csv). For an upstream check, download the [official JSON](https://clinicaltrials.gov/api/v2/studies/NCT06411912) and supply `python analysis.py --source-json NCT06411912.json`; the script compares the snapshot hash and every extracted source field. The archived original source matched all six rows. Computed test statistics and p-values are checked against SciPy's separate summary-statistic Welch implementation (scaling placebo means and SDs where appropriate). See [verification.txt](verification.txt). Agreement demonstrates computational reproducibility on common source inputs, not independent clinical validation.

These are exploratory complete-observation arm comparisons of rounded aggregate values, assuming independence between randomized arms and approximately normal sampling distributions. The analysis cannot reconstruct within-person correlations, site/covariate effects, missingness mechanisms, target slope, quality exclusions or exact sponsor estimands from those marginal summaries; repeated timepoints and secondary outcomes are correlated. No multiplicity adjustment or individual-level data are used. No clinical recommendation or efficacy claim follows. Prepared using AI-assisted source retrieval, coding and analysis; not peer-reviewed.
