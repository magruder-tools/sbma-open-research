# What the mexiletine crossover can tell the next SBMA trial

**Most useful next step.** Ask whether the MEXPRESS investigators retained repeated-stimulation results alongside their room-temperature and cold hand assessments. The Japanese registry explicitly names the percentage decrement. Existing records could help distinguish a change in electrical transmission from a change in speed, practice or other aspects of performance. [The exact fields and a short question for the investigators](recordings.md) are available for review.

**Clinical interpretation.** The published primary result was negative. There is a short-term signal in rapid hand opening and closing. Evidence that the effect is specific to cold is weak. The direction of the functional score difference is encouraging but uncertain. The tongue-pressure finding depends heavily on the analysis and a small subgroup. This exploratory reanalysis does not establish efficacy, sustained benefit, safety for an individual or disease modification. It is unsuitable for treatment decisions.

* [How many people could have improved?](counts.md) · [How the registered parallel study changes the question](parallel.md)
* [Data sources](sources.tsv) · [Methods and replay](methods.md) · [Early predictions](plan.md) · [Project index](../README.md)

## Three comparisons of the same 20 participants

[Yamada et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9639628/) randomized 20 Japanese participants with SBMA and cold-related weakness to two four-week treatment periods, separated by a one-week washout. Ten received mexiletine first and ten received placebo first. We used main Tables 3–4 and [supplementary Tables S3–S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC9639628.1/ACN3-9-1702-s001.pdf). The [2018 protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC6144396/) describes the primary endpoint and secondary outcomes.

The table uses mexiletine minus placebo throughout. Lower is favorable for latency. Higher is favorable for scores, pressure and counts. Intervals are nominal 95%. Period columns use changes from the start of that period.

| Outcome | Published mixed model | Raw paired change difference | Period 1 | Period 2 |
|---|---:|---:|---:|---:|
| Primary cold–room latency gap, ms | −0.02 (−0.26 to 0.21) | −0.21 (−0.51 to 0.09) | −0.40 | −0.02 |
| ALSFRS-R, points | +0.51 (−0.10 to 1.12) | +0.60 (−0.07 to 1.27) | +0.60 | +0.60 |
| SBMAFRS, points | +0.30 (−0.49 to 1.09) | +0.20 (−0.73 to 1.13) | −0.20 | +0.60 |
| Tongue pressure, kPa | +1.33 (0.20 to 2.45) | +0.20 (−2.41 to 2.81) | +1.97 | −1.58 |
| Hand cycles, room | +0.14 (−1.69 to 1.97) | +1.40 (−1.18 to 3.98) | +2.60 | +0.20 |
| Hand cycles, cold | +1.43 (0.59 to 2.27) | +1.85 (0.41 to 3.29) | +2.90 | +0.80 |

The published model and descriptive paired changes address different summaries. We cannot recover the full fitted model from the report. Repeated participants, prior treatment and period effects complicate interpretation. The two periods are **not independent replications**. [All 16 comparisons](results/contrasts.csv) · [period-one baseline adjustment](results/period1_ancova.csv).

## A signal in speed, with an important alternative

The hand count is completed grip and release cycles in ten seconds. It differs from maximal grip strength. Before any crossover, participants on mexiletine improved by 4.2 cold cycles on average and those on placebo by 1.3. The difference is +2.90 (Welch interval +0.77 to +5.03). Adjusting for the first baseline using a common slope gives +2.90 (+0.71 to +5.10). This reduces concern about carryover as a complete explanation.

There are three limits.

1. **Temperature.** In the first period the raw contrast was +2.60 cycles at room temperature as well. Across both periods, the difference of the two raw treatment contrasts is 1.85 − 1.40 = **0.45 cycles**. The unreported correlation between them matters. Even the smallest mathematically possible SD of their difference is 5.51 − 3.08 = 2.43. A conventional paired t interval is at best about −0.69 to +1.59. This check concerns the raw changes. The published mixed-model interaction would require its own covariance. A significant result in cold and an inconclusive result at room temperature do not establish an interaction. [Temperature sensitivity](results/temperature.csv).
2. **Practice or timing.** Mean cold-cycle gains across arms were 2.75 in the first period and 1.00 in the second. At room temperature they were 2.30 and −0.30. The second periods started higher. Alternative tests of time using change scores give nominal P about .007 and .031, respectively. The study's fitted period tests in S5 gave .549 and .936. This difference can reflect the use of a different outcome definition or model. No cause of the drift can be singled out. [Period transitions](results/transitions.csv) · [checks](results/arithmetic.csv).
3. **Multiplicity.** Applying Holm's method to the 15 secondary comparisons in published Table 4 gives about .030 for the cold count. Including all 30 P values from S3 raises this to about .090. These are sensitivity families selected for this analysis. Neither overcomes a failed primary endpoint. [Sensitivity](results/multiplicity.csv).

## Tongue pressure and prior leuprorelin

The paper discusses prior leuprorelin use and possible carryover. All five people with prior use started with mexiletine. The overall contrast of +0.20 kPa from S6 combines +4.93 in five with prior exposure and −1.38 in 15 without. Could that simply reflect the treatment order? Comparing the two subgroups **within the same order** gives an additional clue.

| Sequence and prior exposure | n | Mean change on mexiletine, kPa | Mean change on placebo, kPa | Difference, kPa |
|---|---:|---:|---:|---:|
| Mexiletine first, prior use | 5 | +4.15 | −0.78 | +4.93 |
| Mexiletine first, no prior use | 5 | −0.33 | +0.94 | −1.27 |
| Placebo first, no prior use | 10 | −1.50 | −0.06 | −1.44 |

The missing middle row follows from the two independent partitions in S4 and S6. The ten mexiletine-first participants on average changed by 1.91 on mexiletine and 0.08 on placebo. Subtracting the five previously exposed gives 2 × (1.91 − 0.08) − 4.93 = **−1.27** for the other five. There is a 6.20 kPa difference by history even at the same order. The five with prior use account for the entire positive pooled **raw** mean. The association with history remains uncertain. The SD of their contrast alone was 6.75 kPa. Even favoring a difference with unknown subgroup covariance and rounding, a two-sided Welch comparison within the same order gives P above .10. The subgroup is observational and small. This does not demonstrate an interaction between treatments.

ALSFRS-R raw contrasts for the same three groups are +0.60, +0.40 and +0.70 points. Cold-cycle contrasts are +2.8, +4.4 and +0.1. Here order is a particularly important alternative explanation. [History calculations](results/history.csv) · [variance argument](methods.md).

## What would change the interpretation?

The recorded first-period changes favor a closer look at dexterity and the ALSFRS-R. A blinded comparison of later independent data, a direct temperature interaction, the model specification and an account of missing or unreported measurements could distinguish several explanations. The newer registered trial's functional endpoint is useful, although it cannot by itself reproduce a specific change in cold hand speed. The original study excluded people with certain heart conditions, including Brugada-type ECG findings. Its authors specifically flag uncertainty about longer-term cardiac effects.
