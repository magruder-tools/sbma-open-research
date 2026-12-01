# Clinical treatment evidence · BVS857 MRI missingness sensitivity

SBMA Open Research · 1 December 2026 · preliminary secondary research

## TE-12 — The BVS857 MRI point contrast can be sensitivity-checked without inventing individual outcomes
**Status: arithmetic sensitivity analysis; adjusted estimand unresolved.**

Grunseich and colleagues' 2018 exploratory randomized trial allocated 18 people to BVS857 and nine to placebo in its main efficacy cohort. The published day-85 MRI comparison includes 15 and nine, respectively; three active-arm observations were excluded prospectively because their MRI quality did not meet the required standard. Table 3 reports the arithmetic paired mean change in thigh muscle volume (TMV) as **+2 cm³** and **−110 cm³**, respectively. These paired changes are not differences between all available time-point-specific sample means.

The published, prespecified baseline-adjusted geometric-mean ratio was 1.037 (90% CI 1.009 to 1.065; one-sided p=.0164 in the EU registry). These are already established published results, not a new efficacy analysis. The functional comparisons did not establish benefit.

**New analysis:** The complete-pair unadjusted mean-change difference is 112 cm³. As an explicitly hypothetical full-randomized-cohort sensitivity calculation, let the mean of three unavailable paired changes in the active arm equal x cm³. The full active mean would be (15 × 2 + 3x)/18; subtract the complete placebo mean of −110. A mean x of **−670 cm³** would make that unadjusted point difference exactly zero. Under nearest-integer rounding of the published paired mean changes, the corresponding interval for this threshold is approximately −675.5 to −664.5 cm³. If the missing mean instead equalled the placebo mean, the hypothetical contrast would be +93.33 cm³. These are purely algebraic scenarios; no missing outcomes have been estimated.

| Hypothetical average for the three unavailable active changes (cm³) | Full active mean minus complete placebo mean (cm³) |
| ---: | ---: |
| −1000 | −55.00 |
| −800 | −21.67 |
| −670 | 0.00 |
| −500 | +28.33 |
| −330 | +56.67 |
| −220 | +75.00 |
| −110 | +93.33 |
| 0 | +111.67 |
| +2 | +112.00 |

**Interpretation and limits:** This addresses only the direction of one raw mean-change point contrast, not its significance, confidence interval, clinical plausibility, adjusted geometric-mean estimand, missing-at-random assumption, or clinical importance. A participant with no usable baseline or follow-up MRI has no observed paired difference. We do not reconstruct patient records or impute observed values. The study's analyzed primary estimator uses a different scale and adjusts for baseline. Its missing-data sensitivity requires information unavailable in the aggregate table. Day-106 and day-134 follow-up p-values reported in the article were .08 and .11 respectively, with no basis here to establish durability or to infer absence of effect. The study's reported imaging endpoint should not be substituted for motor or patient-important outcomes.

An additional source nuance: the sponsor-hosted patient results summary (pp. 6–7) acknowledges that the observed contrast reflected an unexpectedly steep decline in the placebo group rather than active-arm muscle gain, and indicates that further studies of this candidate were not planned at the time of that summary. That caution is a source interpretation rather than evidence of a randomization failure. It cannot determine current pipeline status or independently invalidate the primary randomized comparison.

For future source-based validation, retain the exact analyzed denominators, report the prespecified adjusted estimate and missingness analysis, and distinguish structural imaging from functional and patient-important outcomes.

**Reproduction:** run `python reproduce.py` in this directory. `inputs.csv` transcribes public paired counts and mean changes; `results.csv` contains purely hypothetical scenario outputs. No additional packages, network or participant data required. The sensitivity threshold is exact under the printed point values; rounding bounds assume conventional nearest-integer display.

Sources: [Grunseich et al. 2018, full accepted manuscript, Table 3 and Methods/Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC6415539/); [EU Clinical Trials Register, EudraCT 2013-002608-15, primary TMV endpoint](https://www.clinicaltrialsregister.eu/ctr-search/trial/2013-002608-15/results); [Novartis-hosted CISCRP patient results summary, pp. 6–7](https://www.novctrd.com/ctrdweb/patientsummary/patientsummaries?patientSummaryId=168#page=7).
