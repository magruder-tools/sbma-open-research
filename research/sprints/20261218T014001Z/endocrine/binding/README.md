# H03 | A higher total testosterone level can travel with binding protein

AI-assisted, preliminary · 18 December 2026, 08:47 and 09:24–09:35 UTC · Human survey sensitivity and mathematical bounds · [Starting question](../forecasts.md)

The German cardiac study in SBMA reported high total testosterone in 6 of 29 men. It also reported a mean sex hormone-binding globulin (SHBG) concentration of about 60 nmol/L. In US community men, shifting the comparison group to that SHBG distribution moves total testosterone up substantially. Calculated free testosterone barely moves. The size of the shift varies across survey periods.

**Measure the binding protein and the free hormone before interpreting a high total level as evidence for greater androgen exposure.** SHBG could itself be altered by SBMA or its metabolic effects. Conditioning on it could hide part of a genuine disease effect. This is a comparison of reference profiles, with no causal or diagnostic interpretation.

![Jackknife intervals for the change in total and calculated free testosterone after adding SHBG matching to age matching](change.svg)

## H03a–b | An alternative reference for the same published numbers

In the August 2021–August 2023 US survey (L), 2,130 men aged 27–78 had the required measurements. First match the age mean and SD of the German cohort (55.7 ± 11.9). Then also match the mean and SD of SHBG (60.28 ± 21.1), **without fitting any testosterone or LH outcome**. T = total testosterone. LH = luteinizing hormone.

| Quantity | Age only | Age and SHBG | Reported in Ulm |
|---|---:|---:|---:|
| SHBG, nmol/L | 40.01 | 60.28 | 60.28 |
| T, nmol/L | 15.43 | 20.15 | 19.40 |
| T above 7.40 µg/L | 6.85% | 19.72% | 20.69% |
| LH, IU/L | 6.32 | 6.93 | 7.91 |
| LH above 8.60 IU/L | 17.60% | 22.46% | 28.57% |
| Mean T × LH | 96.96 | 138.37 | [Unresolved](../../hormones/) |
| T × LH above 138 | 19.41% | 39.40% | [Unresolved](../../hormones/) |
| Calculated free T, nmol/L | 0.2955 | 0.2994 | See [H03d](limits/) |
| 100 T / SHBG | 43.11 | 35.60 | — |

The change in T was **+4.72 nmol/L** (95% survey interval +4.08 to +5.36) while the calculated free T change with measured albumin was +0.0039 (−0.0043 to +0.0121). The simple free androgen index 100 T / SHBG moved downward. These measures are mathematically related to SHBG and answer different questions. The US comparison group is neither a set of clinical controls nor a sample from Germany.

In a log-linear survey model adjusted for age, BMI, squared terms and visit session, the estimated geometric ratios per doubling of measured SHBG were 1.476 for T, 1.219 for LH, **1.799 for T × LH**, 1.023 for calculated free T and 1.247 for calculated free T × LH. The latter still varies with SHBG. The calculations cannot establish receptor function. [Estimates and intervals](association.csv)

**Checks.** The effective weight-based sample size after calibration was 543. The largest weight was 1.21%. Matching age and SHBG gave mean T of 20.28 in the no-prescription subgroup, 20.13 with additional BMI targets of 28 ±5, 21.35 on fasting mornings, 19.96 at ages 32–79 and 19.88 including the entire top-coded age-80 group. The [Ulm study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9217903/#Tab2) measured 29 T and 28 LH values from a cohort of 30. The [overlapping thesis](https://doi.org/10.18725/oparu-37992) gives ages 32–80 and SHBG mean 60.28. See [B06 and source locators](../../hormones/) for the range and unit problems. Age targets describe the full cohort and could differ slightly among those assayed.

## H03c | High product or both high?

These criteria define very different groups. In [H01](../results/primary.csv), at Italian age targets, **0.96%** of survey men exceeded both T 29 nmol/L and LH 8 IU/L. **19.68%** exceeded the product threshold of 138. In 4.86% of the entire comparison group both components were inside the Italian reference intervals and the product exceeded 138. [Querin et al., Table 2 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975824/#JNNP2015311305TB2) describe two men with simultaneous high T and elevated “LH/FSH”. This wording cannot securely identify the LH-only intersection. No estimate of clinical specificity follows from comparing those counts. This was a recheck of previously tabulated outcomes.

## H03e | A prespecified challenge across periods

The initial prediction of closing at least half the T gap held in L. After seeing L, I predicted a rise of at least 3 nmol/L and a final level ≥18 in each earlier survey, with less than 10% change in calculated free T at fixed albumin. **Both predictions for the magnitude of the total T result failed twice.** The free T prediction held. The mean LH increase in P was 0.86 IU/L (0.39–1.33), within the predicted 1.5. Other hormone summaries in these periods had been seen in [T19](../../T19/survey.md) and [H04](../time/). These are new comparisons in distinct survey periods, not independent samples of SBMA.

| Survey | Men | Mean T, age only → also SHBG | Change, 95% jackknife interval | Relative change in calculated free T¹ |
|---|---:|---:|---:|---:|
| H, 2013–14 | 1,801 | 14.01 → 16.81 | +2.81 (+2.34 to +3.28) | +0.72% |
| I, 2015–16 | 1,953 | 14.48 → 16.86 | +2.38 (+1.83 to +2.93) | +0.18% |
| L, 2021–23 | 2,130 | 15.43 → 20.15 | +4.72 (+4.08 to +5.37) | +1.74% |

¹ Albumin fixed at 43 g/L for all periods. P, 2017–March 2020, supplies LH and SHBG, with no T in this file. Fasting morning estimates of T after both targets were 18.52, 18.14 and 21.35, respectively. A second optimizer reproduced the L targets. The 27 [sensitivity combinations](targets.csv) for the clinical age mean, SHBG mean and SD gave L T from 17.09 to 22.98. These vary each target by its own approximate normal-sample uncertainty. This range is a scenario analysis, with no simultaneous coverage claim. [All comparisons](replication.csv)

## H03f–g | Is there a transferable SHBG scale?

[Period estimates](periods.csv) for ages 55–79 after common age and BMI calibration (65 ±6 years and 28 ±5 kg/m²) show a similar decline across periods in men and women.

| Group | H | I | P | L | Ratio of later to earlier¹ |
|---|---:|---:|---:|---:|---:|
| Women | 74.13 | 74.30 | 63.16 | 61.33 | 0.839 (0.796–0.884) |
| Men | 53.27 | 57.43 | 49.08 | 46.37 | 0.862 (0.820–0.907) |

¹ Geometric mean of the two later arithmetic means divided by that of the earlier pair. Equal period weights. The prediction for women was at least 8% lower. [Restricting mornings, capping values and comparing geometric means](shifts.csv) gave similar results. These comparisons do not adjust for all changes in health, medications or survey participation.

All five [CDC method manuals](methods.csv) describe method 1031, a Roche cobas e 411 and the same reagent and calibrator product numbers. Earlier documents describe mixing experiments. Later documents include NIBSC 08/266 reference checks. Precision and recovery descriptions repeat across documents. They cannot establish the difference for an identical specimen assayed in two periods. No direct split-sample bridge was verified. The H testosterone method change is addressed in its codebook. The released data already incorporate a regression adjustment for the older method.

**Deliberate sensitivity scenario.** Multiplying earlier men's SHBG by 0.839 before matching raises the corresponding T means from 16.81 and 16.86 to 18.42 and 19.06. This illustrates the size a common scale effect would need to have. Do not apply it as an assay correction. [Results](scale.csv)

## Methods and decision

* [H03d and H03h](limits/) use aggregate bounds to ask whether the German results could reproduce a different cohort’s high measured free testosterone. At fixed albumin 43 g/L, the upper bound on the **calculated sample mean** is 10.56 ng/dL even with only 28 pairs. The measured NIH baseline mean was 13.85 by equilibrium dialysis. No inference of a population difference follows.
* **H03a–b 5/10, H03c 3/10, H03e 5/10, H03f 4/10, H03g 3/10.** High confidence in the numerical sensitivities, low confidence in a specific explanation. **Potential 7/10** if measurements on common reference specimens and characterized SBMA samples show which hormone measurements predict independent markers of androgen action. Study designers should preserve both components, SHBG, albumin, visit timing and a direct free hormone assay in a validation subset.
* [H03 methods, references and rerun](METHODS.md) · [All weighting results](profiles.csv) · [Full survey code](profiles.py)
