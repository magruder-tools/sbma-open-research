# H1–H3 · What the AJ201 biopsy and function charts can tell us

**27 December 2026 UTC · AI-assisted secondary analysis of sponsor disclosures.** [Original charts, slides 13–15](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf#page=13) · [Earlier analysis of clinical margins](../../../treatment-evidence/#te-04--aj201-presentation-uses-responder-share-percentages) · [Sources and checks](methods.md) · [Prediction](forecast.md)

**Ask for the two receptor measurements and the functional outcomes in the same people.** The sponsor describes an analysis of total mutant androgen receptor (mAR) and another of material enriched for nuclear proteins. It reports no significant difference between groups for the former. The widely cited 53% versus 17% comes from the latter, after applying a reduction threshold. The aggregate charts allow strong and weak agreement between the nuclear result and patient function. They also force some disagreement between a blood marker and function.

## H1 · The extraction matters

The [phase 1/2a registry, NCT05517603](https://clinicaltrials.gov/study/NCT05517603#outcome-measures), lists safety as primary. A secondary measure compares change from baseline in skeletal muscle mAR protein between AJ201 and placebo, with samples at visit 2/week 1 and visit 5/week 12. The displayed outcome field does not specify a nuclear fraction or 50% cutoff. The protocol and analysis plan would be needed to establish the intended assay and threshold. No results were posted there at this check.

The [sponsor's May 21, 2025 release](https://www.ajpharm.com/news/index/2/148), section on mutant androgen receptor, describes both extractions. The [April 2026 presentation, slide 13](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf#page=13) identifies the tibialis anterior muscle. It shows **9/17 treated and 1/6 placebo** with a large reduction in nuclear-enriched mAR. The wording says at least 50%, the arrow says greater than 50%. We use the plotted counts. No values at exactly 50% can be determined. RNA sequencing is also reported, including a pathway result for NRF2. These sources give no participant-linked RNA matrix, SLN results or denominators for an RNA–function comparison.

* A nonsignificant total-protein comparison does not establish equivalence. Different endpoints, assay precision, extraction yields, normalization, cellular composition, or a biological change in localization could produce different summaries. A difference in statistical significance does not test a difference between assays.
* **What to check next.** Recover prespecified definitions, sample flow by arm and visit, blinded assay quality records and within-person changes in both extracts. Compare treatment contrasts for nuclear and total protein on compatible relative scales. Measure their covariance. Only interpretable, comparable fractions with stable recovery can support a localization inference. In a small study, show actual distributions and uncertainty alongside any threshold.

## H2 · A blood marker and daily function can disagree

The sponsor's slide 14 reports 17 treated and eight placebo participants. Slide 15 has 23 positions per measure. Blue denotes AJ201 and green denotes placebo. The favorable side includes **stable** as well as improving participants. The charts do not establish a clinically important change. The table uses the same reading for each column of the chart, with a separate definition for slide 13.

| Favorable classification | Treated | Placebo | Treated minus placebo, shown | If both additional placebo outcomes were available¹ |
|---|---:|---:|---:|---:|
| Nuclear mAR threshold | 9/17 | 1/6 | +36.3 pp | +15.4 to +40.4 pp |
| Creatine kinase (CK) | 14/17 | 0/6 | +82.4 pp | +57.4 to +82.4 pp |
| Myoglobin | 11/17 | 1/6 | +48.0 pp | +27.2 to +52.2 pp |
| Six-minute walk | 11/17 | 4/6 | −2.0 pp | −10.3 to +14.7 pp |
| SBMA Functional Rating Scale (SBMAFRS) | 10/17 | 1/6 | +42.2 pp | +21.3 to +46.3 pp |
| Physical functioning, QoL-PF | 13/17 | 2/6 | +43.1 pp | +26.5 to +51.5 pp |

¹ Percentage points, allowing zero, one or two additional favorable outcomes within the eight-person placebo roster. This bounds possible counts. It supplies neither an uncertainty interval nor an estimate of efficacy. The basis for the two absent observations is unknown. [Exact fractions](results/contrasts.csv)

**Even without matching names, some disagreement is unavoidable.** Assume every bar refers to distinct individuals in the same 17- and eight-person rosters, and that each assessed person falls into exactly one of the two displayed categories for that measure. A different subset of six placebo participants may appear in each bar.

* In 17 treated participants, 14 are on the favorable side for CK and seven worsened on SBMAFRS. There must be **at least four** in both sets because 14 + 7 − 17 = 4. The range is 4–7. For CK favorable with worse walking it is **3–6**.
* Of eight placebo participants, at least **two** had worse CK and stable or improved walking. The chart shows six with worse CK and four with favorable walking. Even if the subsets differ, 6 + 4 − 8 = 2.
* Among the nine treated participants meeting the mAR threshold, **2–9** could be stable or better on SBMAFRS. The corresponding rate minus that in the eight below the mAR threshold could range from **−77.8 to +87.5 percentage points**. Even the direction of the individual association is undetermined.

[Every marker–function pair](results/pairs.csv) · [Several outcomes together](results/joint.csv). Each bound is attainable for that question. Endpoints of different ranges need not be jointly attainable. The first two conclusions concern the chart's short-term categories only. They do not measure long-term surrogacy, mediation or individual treatment effects.

## H3 · How strong is the rank information?

Slide 13 also reports that the five largest nuclear mAR decreases were all in the treated group. Combine this with the threshold counts and assume distinct comparable changes. Across the 17 × 6 = 102 possible treated-placebo pairs, how often was the treated participant's reduction larger?

* The nine higher-reduction treated observations beat the five lower-reduction placebo observations, forcing 45 wins. At least five also beat the one higher-reduction placebo observation. The lower bound is **50/102 (49.0%)**.
* The one higher-reduction placebo observation must beat at least the eight treated observations below threshold. The upper bound is **94/102 (92.2%)**. Permuting values within each side of the cutoff can attain both limits. Slide order within each side is unspecified.
* If two additional placebo observations could fall anywhere, the full-roster bounds are **50–128 of 136 (36.8%–94.1%)**. [With and without the top-five statement](results/rank_bounds.csv)

The position of the 50% cutoff and treatment allocation matter. The chart can favor treatment on its binary classification while leaving open whether a randomly selected treated observation usually exceeds a randomly selected placebo observation. Neither question is equivalent to the registered protein-change comparison.

**Evidence priority.** High confidence in the arithmetic conditional on the chart reading. Moderate confidence that these figures describe the intended trial subsets. Low confidence about individual agreement, clinical importance or mechanism. The highest-value new information is a blinded, arm-specific joint table with explicit missing categories and continuous paired changes. No individual records are required to check the main counts.

[H4 · Which existing muscle studies could support a linked comparison?](registry.md)
