# W15 | A swallowing comparison that changes when the right denominator is used

AI-assisted, preliminary · 18 December 2026 UTC · **Human trial, denominator check and unresolved score direction**

**08:18 UTC correction to the initial 04:29–04:39 UTC check.** The journal supplement is available through [BioStudies S-EPMC3056353](https://www.ebi.ac.uk/biostudies/studies/S-EPMC3056353) as [NIHMS267238-supplement-01.pdf](https://www.ebi.ac.uk/biostudies/files/S-EPMC3056353/NIHMS267238-supplement-01.pdf). We inspected Supplemental Table 6 (printed pp. 15–16, PDF pp. 16–17). It separates all six grades, but supplies no joint trajectories or explicit direction key.

| Visit | Baseline-evaluated subgroup, placebo / active | Expanded assessments, placebo / active |
|---|---:|---:|
| Entry | 6 / 9 | — |
| Month 12 | 4 / 6 | 21 / 17 |
| Month 24 | 5 / 7 | 23 / 21 |

**The registry counts match the expanded 24-month examination exactly.** They remain unsuitable for the calculation of *change from baseline* in those with both measures. The earlier suggestion of 6 / 9 as a possible month-12 pair of counts is superseded by 4 / 6 in the supplement. Both 4 and 6 fit the corresponding six-grade mean grid. Inclusion of the same people within each pair of assessments is inferred from the labeling and trial design. The coding direction remains unresolved.

## Initial record preserved with the caveat above

The US dutasteride trial measured **both** material left behind the tongue and repeated swallowing with thin liquids, purées and solids. These are close to the two observations separated in [W13k/p](patterns.md). However, the published trial summary averaged them together. It cannot test whether taking extra swallows adds information about eating difficulty.

There is a concrete risk to evidence synthesis. Taking the registry's displayed counts as the denominators for a simple 24-month contrast gives a nominal P around .013. Using the paper's actual numbers with that measure gives a P around .21. The registry itself reports a different analysis including both visits, P=.11. Neither the authors nor the registry claim the .013 result.

## Sources inspected

* [Fernández-Rhodes et al., Methods, Swallow function](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#P24), [Table 4, swallow score average, notes a–b](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#T4), Results on secondary outcomes and rates of decline, Discussion. Fifty men were randomized. Swallowing assessment was added after trial initiation. Fifteen men with bulbar complaints received initial evaluations. Investigators selected these six observations from 25 domains based on the abnormalities seen at baseline.
* [ClinicalTrials.gov NCT00303446, Results, Swallow Score Average](https://clinicaltrials.gov/study/NCT00303446?tab=results) and the [public API record](https://clinicaltrials.gov/api/v2/studies/NCT00303446), sixth entry of resultsSection.outcomeMeasuresModule.outcomeMeasures, also the protocol's secondary outcomes. The registry and publication describe one trial. The current registry also lists 23 placebo and 21 active participants in the overall 24-month efficacy comparison. The registry swallow entry displays those same counts and no time-specific denominators. A baseline change for that many people would require additional baseline data, imputations or a different definition.
* I could inspect the public author manuscript and registry. At the first check I could not verify the separate NIHMS267238 supplemental PDF at the publisher or PMC. The later BioStudies check above supersedes this limitation. The manuscript's Swallow function paragraph ends abruptly. An omitted explanation of reversal remains possible.

## Arithmetic

| Baseline to 24 months | Placebo | Dutasteride |
|---|---:|---:|
| Paper baseline count and average | 6, 3.67 | 9, 3.69 |
| Paper count for change, mean ± SD | 5, −0.53 ± 0.46 | 7, −0.14 ± 0.54 |
| Registry displayed count, mean ± SD | 23, −0.53 ± 0.5 | 21, −0.14 ± 0.5 |

The paper's active-minus-placebo change is +0.39, 95% interval −0.28 to +1.06. A pooled two-sample t calculation from the rounded paper values gives −0.275 to +1.055 approximately. Welch gives −0.260 to +1.040. The paper's P=.11 uses the longitudinal comparison, consistent with the registry's description of a generalized estimating equation model including 12 and 24 months.

Holding registry means and SDs fixed, the 24-month Welch SE is **0.151 using 23 and 21, versus 0.293 using 5 and 7**. Allowing for rounding in all four registry change statistics gives conservative two-sided P ranges .005–.034 and .159–.304 respectively. This illustrates a risk for analysts reusing registry entries. It has no confirmatory efficacy interpretation.

If each average used six equally weighted whole grades, its sum times six would be an integer, and the integer sum of squares would have the same parity. All four paper rows pass these necessary checks. At 12 months the registry means −0.25 and +0.06 fail on that grid using the **24-month** paper numbers 5 and 7. Counts 6 and 9 pass. Allowing half-grades removes the problem. The larger registry denominators also pass the arithmetic check, contrary to my initial expectation. The reasons to use smaller numbers are the protocol timing and the explicit paper rows. At this stage neither the grading grid nor the 12-month denominators had been confirmed.

## Which way does the scale run?

The PMC manuscript Methods labels 1 as normal and 4 as severe, while the registry says 1–4 runs from abnormal to normal. The manuscript describes the negative placebo change as a decline. An analysis reversing raw grades would reconcile these statements. [Rhodes et al., Methods, Self-assessment testing](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/) explicitly reversed a **different** measure of activities of daily living in the same recruitment cohort. That makes reversal plausible here without establishing it.

Even with known direction, a percentage of the group's initial average depends on where the scale starts. Halving −0.53/3.67 gives the cited −7.2% per year. **Relabeling the same ordered categories 0–3 gives −9.9% per year** and reversing the 1–4 scale gives +19.9%. The initial average covers six and the changes only five in this arm. The authors separately describe a change from months 12 to 24 in 21 placebo participants. The main text omits the paired component changes. Do not treat either percentage as a stable natural-history rate.

**Impact 5/10.** High confidence in the denominator issue for reuse, moderate that the raw grades were reversed, low for anything treatment related. A meta-analyst can avoid nearly halving the standard error. **Potential 7/10** if the existing 12- and 24-month films support the W13 hypothesis across textures and changes in swallowing-related daily activities. First recover the grade key and paired count at each visit. Then report each texture's residue and repeat-swallow grades separately, alongside the eating question and their within-person changes. This could test a substantive question using examinations already performed. The original symptomatic subset, selected domains and treatment exposure limit generalization. Participants overlap with other reports from the NIH study.

**Chronology.** At 04:29:27 UTC after reading the registry and manuscript narrative, I expected a baseline average near 3.68 in placebo and under ten treated participants with paired scores. Both held. At 04:36:44 before recomputing, I predicted the discrepancy in nominal 24-month tests and the 12-month grid issue. The large-count grid prediction failed. All checks were post hoc.

Run `python3 -B film_trial.py` with Python 3.10+ and SciPy. [Code](film_trial.py) · [Expected output](film_trial-results.txt)

[W15c–f · Corrected component checks and sampling precision](visits/)
