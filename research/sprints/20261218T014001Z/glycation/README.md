# B07 · Does diabetes explain a lower serum glycation marker in men with SBMA?

*18 December 2026 · AI-assisted secondary analysis of public aggregates. Exploratory. No patient-level records or diagnostic claims.*

A 2013 Ulm dental dissertation found **lower serum Nε-carboxymethyllysine (CML)** in men with spinal and bulbar muscular atrophy (SBMA, Kennedy disease) than in population controls. The author identified a missing comparison in men without reported diabetes. The published summaries put a tight limit on a sign reversal after that exclusion. They leave open a **vanishingly small difference**. Age, selection, collection time and calendar year remain serious rival explanations.

The useful next question concerns the measurement. Does a lower serum immunoassay signal persist for chemically measured protein-bound CML per lysine when differences in fat mass, filtration and blood collection are addressed? [Evidence and opposing explanations](MECHANISMS.md) distinguish free molecules, carrier proteins and tissue findings. This pilot does not establish a change in tissue glycation or indicate a treatment.

**B07a · 03:36–03:57 UTC, verified 06:21.** Current impact **4/10**. A metabolic biomarker team can retain the observation and test assay specificity and sampling before treating the comparison as a disease effect. High confidence in the conditional mean bounds after checking Tables 2–4 and rerunning the six tables. Low confidence in a biological difference. Potential **6/10** if contemporaneous, independently recruited cohorts show lower protein-bound CML per lysine by chemical analysis and clarify the link with body composition. The original missing comparison remains worth reporting even if the mean direction is fixed. Its magnitude, uncertainty and adjusted interpretation are unknown.

## What the source measured

[Anja Jerg, University of Ulm dissertation, 2013](https://doi.org/10.18725/OPARU-3485) · [PDF](https://oparu.uni-ulm.de/bitstreams/d9f3bf5e-8924-4212-9b8c-37d8563ab2e7/download). Printed pages cited. See [source hashes](source_hashes.tsv) for the inspected version.

| Table 2, p. 16 | Kennedy study | EMIL population sample |
|---|---:|---:|
| Men included | 53 | 53 |
| CML, ng/mL, mean ± SD | 475.2 ± 81.0 | 522.6 ± 114.5 |
| Reported diabetes, yes / no | 7 / 46 | 1 / 52 |
| Age, years | 56.1 ± 10.7 | 41.1 ± 14.9 |
| BMI, kg/m² | 25.7 ± 4.5 | 25.8 ± 4.5 |
| Smoking, yes / no | 5 / 48 | 13 / 40 |

The mean gap was 47.4 ng/mL or 9.07% of the EMIL mean. The stated two-sided Wilcoxon rank-sum p=.0268 applies to the **full groups** (§2.3 p. 15, Table 2 and p. 17). The discussion p. 20 instead prints p=.000. The latter conflicts with the results. The categorical p-values for diabetes and smoking reproduce at .0601 and .0385 with two-sided Fisher and uncorrected Pearson tests. §4.5 p. 24 identifies the missing diabetes breakdown and concludes diagnostic relevance was unconfirmed.

* **Selection.** EMIL, November–December 2002, contributed 53 selected from 1,037 adult men aged 18–65 among 2,445 participants (pp. 8–10). Despite a stated matching objective, mean age differs by 15 years. Kennedy recruitment, 2010–July 2012, included 77 men. All 19 Rostock participants and five others were excluded for missing information (pp. 12–13). An omitted mean of 627.3 in the 24 would bring the 77-person mean to the published EMIL mean. An omitted mean of 472.6 among the 984 other EMIL men would bring the 1,037-person mean to the published Kennedy mean. These tipping values illustrate selection sensitivity. Neither mean is observed. German SBMA reports from overlapping centers should not be counted as independent replications without a cohort crosswalk.
* **Ascertainment.** Diabetes and smoking came from histories. EMIL measured height and weight while Kennedy used questionnaires. The thesis describes diagnosed Kennedy disease without establishing a common genetic confirmation procedure for all 53 in these methods. Blood collection was 08:00–10:00 fasting in Kennedy versus 14:00–21:30 in EMIL (pp. 10, 13). A common Ulm competitive 4G9 assay on processed serum was described (pp. 11–12, 14). Both workflows mention −30°C preservation. Storage duration, batch comparability and the exact EMIL participants’ fasting times remain unresolved. The design cannot separate group, calendar period and collection window.
* **Scale.** Table 2, methods p. 12 and p. 17 use ng/mL. Figure 1 p. 18 labels its overlapping numerical scale ng/dL. Its whiskers and boxes lack an explicit definition. Only the conditional figure analyses below use graphical features.

## How much could exclusion change the means?

Let n denote group size, d the number removed, q=n−d retained, m the full mean, s its SD and x the retained mean. Total squared deviations are at least the between-subgroup sum of squares, n q (x−m)² / d. Thus

**|x−m| ≤ s √[(n−δ)d / (n q)]**, where δ=1 for sample SD and 0 for population SD.

This bound is sharp for the mean and variance alone. Equality occurs when each subgroup has a constant value. All limiting values here are nonnegative. Treating the printed means and SDs as rounded to the nearest 0.1, use each SD plus 0.05, Kennedy mean plus 0.05 and EMIL mean minus 0.05.

| Assumptions | Max retained Kennedy | Min retained EMIL | Lower bound on EMIL − Kennedy, ng/mL |
|---|---:|---:|---:|
| Table 2, sample SD | 506.567 | 506.815 | +0.248 |
| Table 2, population SD | 506.867 | 506.665 | −0.202 |
| Population SD plus loose quartile conditions | 505.283 | 507.702 | +2.418 |
| Either SD and every observation inside 300–900 | 501.918 | 515.291 | +13.373 |

Under sample SD the mean remains lower after **any** seven Kennedy and one EMIL exclusions. Under population SD, a reversal would require an omitted Kennedy mean at most 268.81 and omitted EMIL mean at least 1,338.06. These thresholds describe what a reversal would take. No subgroup values were recovered. The table-alone result depends on the reported counts, SD convention and rounding. Unrecorded diabetes and broader metabolic differences are outside this calculation.

The third row assumes the boxes are conventional quartiles on the table’s numeric scale. The displayed edges are around 410 and 520 in Kennedy and 420 and 590 in EMIL. Use deliberately looser bands. If at least 13 values lie at or below a and 13 at or above b, at least 13−d remain in each tail. The within-group squared deviations must then contribute at least (13−d) × [max(0,x−a)² + max(0,b−x)²]. Add this term to the inequality above and solve with (a,b)=(430,500) and (440,560) respectively. This remains conservative. The last row assumes all observations are inside the plotted axis limits and uses totals alone. Hidden outliers could invalidate it.

## Conditional rank check

Only a two-sided p is available. Let U count Kennedy–EMIL pairs with a lower Kennedy value, awarding half credit for ties. Under a no-tie Gaussian approximation without continuity correction, U=1,755 or 1,054 rounds to the reported p=.0268. The first direction would give 62.48% favorable pairs. Dropping any seven plus one removes 417 of 2,809 pairs, so at least (1,755−417)/2,392 = **55.94%** would remain favorable. Exact no-tie and continuity-corrected approximations miss the displayed p narrowly. An exact U or test option cannot be read off from the printed p.

For a second check, assume ordinary quartiles with the center marks representing medians. Their visual order gives first quartile Kennedy < first quartile EMIL and third quartile Kennedy < median EMIL. The first 13 Kennedy observations must be below the highest 39 EMIL, and the next 26 below the highest 26. Thus U ≥ 13×39 + 26×26 = 1,183. Each group has distinct quartiles, limiting its largest tie block to 40 for ordinary quartiles based on adjacent ranks 13–14 and 40–41. A tie below the EMIL median can include at most 26 EMIL values, and one at or above it can include at most 14 Kennedy values. Hence any pooled block has size ≤66.

For N=106 and maximum tie block M, the standard Gaussian rank test has SD(U) at least √{2,809 × [107−(M²−1)/105] / 12}, since Σ(t³−t) ≤ N(M²−1) over tie blocks t. Using M=66 and two-sided p≤.02685 yields |U−1,404.5| ≥274.15, also valid with a conventional continuity correction. The opposite sign would imply U≤1,130.35, contradicting the quartile order. Thus at least **52.74%** of pairs would remain favorable under these graphical and test assumptions. These are conditional bounds on a finite sample, without a subgroup significance test. If the boxes or the test convention differ, retain only the table-based mean calculation.

## Regression diagnostic

Tables 3–4, pp. 18–19, report −0.08459 unadjusted and −0.09300 adjusted (p=.0434), with no clear outcome transformation. An ordinary unscaled concentration difference would be −47.4. Under common complete observations, indicator coding and linear regressions with intercepts, the adjusted coefficient plus the covariate mean shifts times their slopes equals the unadjusted coefficient. Using the displayed covariates gives −.09300 + 15×.00110 − .1×(−.00896) + (6/53)×(−.09265) − (8/53)×(−.00948) = −.084662, compatible with rounding. Height and weight appear in §2.3 but lack coefficients in Table 4. A lognormal moment approximation gives a mean log difference of −.08596. This numerical resemblance cannot establish the transformation. Avoid interpreting the adjusted coefficient as a percentage.

## Reproduction

Run `python3 src/diabetes.py` with Python 3.9+ to regenerate six CSVs under [results](results). [Source code](src/diabetes.py) includes checks on categorical p-values and the exact no-tie distribution. [Initial forecasts](forecasts.md), [follow-up timing](new_forecasts.md) and [outcomes](outcomes.md) separate preread expectations from post hoc calculations. All data inputs are cited public summaries transcribed for this analysis. The package contains no source PDFs or reconstructed participant records.

[Conditional check using Tables 3–4](regression/) · B07b, 18 December 2026. A natural-log interpretation would give stronger bounds. The fitted scale remains unconfirmed.
