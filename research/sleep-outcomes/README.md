# Sleep-related breathing in SBMA: aggregate evidence and identifiability audit (CO-14–CO-15)

**Date:** 2026-12-01 · **Status:** exploratory secondary analysis of two published studies; not peer reviewed.

## Why this matters

Sleep-disordered breathing is a patient-important domain that walking and limb-strength endpoints do not directly capture. Two independently reported, small clinical studies point toward obstructive sleep apnea (OSA) in selected SBMA samples, and one also documents nighttime carbon dioxide retention. Our analysis asks how precisely the available aggregate numbers characterize that signal and what the published summaries cannot resolve. It does not estimate population prevalence, prove causation or establish treatment effects.

## CO-14 — OSA: reproducible signal, imprecise magnitude

**Status: Exploratory secondary aggregate analysis; not peer reviewed.**

Both studies use an apnea–hypopnea index (AHI) threshold greater than five events per hour for OSA. The following denominators and numerators are directly reported in their public abstracts. Intervals in the last column are our own Wilson 95% binomial intervals; they quantify within-sample counting uncertainty under a binomial model, not selection bias.

| Primary report | Observed group | OSA, n/N | Observed proportion (95% Wilson interval) |
|---|---|---:|---:|
| Romigi et al., 2014 [1] | SBMA outpatients | 6/9 | 66.7% (35.4–87.9%) |
| Langenbruch et al., 2021 [2] | Non-ventilated SBMA patients | 14/23 | 60.9% (40.8–77.8%) |
| Langenbruch et al., 2021 [2] | Male chronic-insomnia comparison participants, matched on age and BMI | 6/23 | 26.1% (12.5–46.5%) |

The two SBMA sample fractions are similar in direction and imprecise. In the 2021 study the unadjusted marginal difference is **34.8 percentage points** and the marginal ratio is **2.33**. The 2021 comparison group had chronic insomnia—not an unselected healthy population. Its study is retrospective; the 2014 report examined nine SBMA outpatients and nine age/sex-matched healthy controls. The available 2014 abstract gives no control-group OSA numerator, so we do not supply one or combine the two comparisons.

**New reproducibility check:** The 2021 abstract reports p = 0.02 for the OSA comparison, but does not specify whether the matching was individual or frequency matching, the statistical test, or the within-pair OSA classification. If the 23 comparisons were constructed as individual 1:1 pairs, their margins alone do not uniquely identify a paired test. Let a be the number of pairs in which both participants have OSA; a can be 0–6 given the published margins. The discordant counts would then be 14 − a and 6 − a.

| Both OSA (a) | SBMA only | Comparison only | Neither | Exact two-sided conditional McNemar p (alternative hypothetical calculation) |
|---:|---:|---:|---:|---:|
| 0 | 14 | 6 | 3 | 0.11532 |
| 1 | 13 | 5 | 4 | 0.09625 |
| 2 | 12 | 4 | 5 | 0.07681 |
| 3 | 11 | 3 | 6 | 0.05737 |
| 4 | 10 | 2 | 7 | 0.03857 |
| 5 | 9 | 1 | 8 | 0.02148 |
| 6 | 8 | 0 | 9 | 0.00781 |

This **0.00781–0.11532 sensitivity range** is not a confidence interval or evidence that the published p-value is wrong. It demonstrates missing information required to reproduce an individual-matched analysis from the abstract. Some feasible paired tables are compatible with a rounded p near 0.02, but neither the matching structure nor the pairing count can be inferred. We do not claim the original study used McNemar's test. The underlying studies' clinical sampling and full methods should be evaluated before any pooled or causal estimate.

Sources: [Romigi et al. (2014)](https://doi.org/10.1007/s00415-014-7293-z); [Langenbruch et al. (2021)](https://doi.org/10.1007/s11325-020-02253-4).

## CO-15 — Nocturnal hypercapnia: denominator and overlap matter

**Status: Reproducible missing-status and overlap sensitivity analysis; not peer reviewed.**

The 2021 abstract also reports nocturnal hypercapnia in **3/16 (18.8%, Wilson 95% interval 6.6–43.0%)** SBMA participants with overnight transcutaneous capnometry. Seven of the 23 SBMA participants (30.4%) lacked available capnometry.

- If none of the seven unmeasured participants had hypercapnia, the observed-plus-assumed fraction across the selected 23-person cohort would be 3/23 (13.0%).
- If all seven had it, the fraction would be 10/23 (43.5%).

These are deliberately extreme missing-status sensitivity bounds, not estimates of prevalence or a probability interval. The mechanism of missingness is unknown. Importantly, the public abstract does not cross-tabulate hypercapnia and OSA: **zero to all three** observed hypercapnia-positive participants could have lacked OSA while remaining compatible with the published margins. These numbers do not establish the sensitivity of an OSA classification for detecting hypercapnia, nor whether the two objective measures capture the same participants.

Sources: [Langenbruch et al. (2021)](https://doi.org/10.1007/s11325-020-02253-4).

## What genuinely advances the evidence

The objective sleep signal itself is prior published research, not a new discovery. The new contribution is to quantify its uncertainty and identify exactly which source information would be needed to reproduce the matched comparison and separate the two respiratory phenotypes. The 2025 best-practice guidance already addresses respiratory assessment [3]; this secondary analysis does not revise that guidance.

A bounded research opportunity is a prospective, multicenter sleep-outcome substudy alongside existing SBMA longitudinal cohorts. Its aggregate publication could include recruitment routes and denominators, reasons for incomplete respiratory testing, cross-classifications of sleep-disordered breathing and nighttime carbon dioxide retention, and patient-reported sleep quality/function. Shared definitions and repeated measurements would clarify whether these outcomes add longitudinal information beyond daytime function. Report baseline disease stage and mobility, including outcomes for people who cannot perform walking tests. Whether sleep-related endpoints are responsive, important for treatment studies, or useful for prognosis remains open.

**Limitations:** Targeted primary-source check, not a systematic review. The studies are small, from different clinical settings, and no individual-level data or matching cross-tabulation was available; overlap between the cohorts is not formally verified. The publisher pages accessible for both papers expose abstracts only. Calculations use only explicitly reported integer counts; no inferred participant records, raw source data, synthetic patient-level records or treatment recommendations are provided. No claim of diagnostic accuracy or disease modification.

## Reproduce

Run with Python 3; no dependencies or network access:

```sh
python reproduce_sleep.py
```

Expected output is `sleep-results.txt`. Every published input is listed above. The matched-pair analysis enumerates the seven mathematically possible aggregate cross-tabulations, rather than fabricating a pairing.

## Primary sources and context

1. Romigi A, et al. *Sleep disorders in spinal and bulbar muscular atrophy (Kennedy's disease): a controlled polysomnographic and self-reported questionnaires study.* J Neurol. 2014;261:889–893. [DOI 10.1007/s00415-014-7293-z](https://link.springer.com/article/10.1007/s00415-014-7293-z); [PMID 24590405](https://pubmed.ncbi.nlm.nih.gov/24590405/). **Locator:** abstract, methods/sample description and results.
2. Langenbruch L, Perez-Mengual S, Glatz C, Young P, Boentert M. *Disorders of sleep in spinal and bulbar muscular atrophy (Kennedy's disease).* Sleep Breath. 2021;25:1399–1405 (online 2020). [DOI 10.1007/s11325-020-02253-4](https://link.springer.com/article/10.1007/s11325-020-02253-4); [PMID 33219909](https://pubmed.ncbi.nlm.nih.gov/33219909/). **Locator:** structured abstract, Methods (23 non-ventilated patients, 23 age/BMI-matched chronic-insomnia controls, 16 capnometry records), Results (14/23 vs 6/23, p = 0.02; hypercapnia 3/16).
3. *Best practice recommendations for the clinical care of spinal bulbar muscular atrophy.* 2025. [PMC12479135](https://pmc.ncbi.nlm.nih.gov/articles/PMC12479135/). **Locator:** Respiratory dysfunction section (guideline context, not a primary-study input).
