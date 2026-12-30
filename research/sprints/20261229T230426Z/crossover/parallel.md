# The next study tests function at four weeks

**Record check on 29 December 2026.** [NCT06862596](https://clinicaltrials.gov/study/NCT06862596) and [jRCT2041240174](https://rctportal.mhlw.go.jp/en/detail?trial_id=jRCT2041240174) describe the same planned 68-participant randomized parallel study. The ClinicalTrials.gov version updated 17 November 2026 lists phase 2 and phase 3, active and no longer recruiting, with an estimated primary completion date of 31 December 2027. It had no posted results in the retrieved version. This is a reading of the registry, without access to conduct, masking outcomes, enrollment totals or the final analysis plan.

| Question | [MEXPRESS](https://pmc.ncbi.nlm.nih.gov/articles/PMC9639628/) | Newer parallel study |
|---|---|---|
| Primary measure | Cold–room change in distal latency | ALSFRS-R at four weeks |
| Exposure and design | Two four-week periods in 20 participants | 12 weeks with placebo comparison, planned n = 68 |
| Who enters? | Cold-related impairment of daily living, dominant-hand grip at least 10 kg | Screening ALSFRS-R 24–42, no explicit cold requirement or grip threshold in the two entries reviewed |
| Secondary measures | Includes rapid hand cycling in both conditions and the functional scales | Includes later ALSFRS-R, SBMAFRS, grip strength, tongue pressure, timed and six-minute walks, FVC and PEF |
| What cannot be read from a positive total alone? | Which functions or physiological processes changed | Whether perceived daily function, hand speed, cold-specific performance or long-term progression improved |

Both trials select men with an expanded androgen receptor repeat and have cardiac exclusions. The age and exclusion details differ. A change in short-term symptoms can matter, but four weeks cannot demonstrate altered long-term progression. A negative total score would not decide the unlisted hand-cycling question.

## How much does analysis scale matter?

In the earlier first period the ordinary SD of four-week ALSFRS-R **scores** pooled within arms is 3.27. That of **changes** is 0.82. The first-period common-slope baseline-adjusted residual SD is about 0.85. The estimated slope on starting score is 0.98. With n = 10 per arm, these variability estimates can be unstable. The registry names a score. It does not settle the exact baseline adjustment or the variability expected in another population.

As a sensitivity check, suppose 34 people per arm, complete observations, common normal SD, a two-sided 5% pooled t test, and constant mean shifts. The table uses the noncentral t distribution. For a residual SD this is an approximate comparison. It omits uncertainty from estimating baseline slopes. The 0.51 and 0.60 choices refer to the published mixed coefficient and raw change contrast in a small exploratory trial. Neither is an established true effect.

| Assumed within-arm SD in points | Power if shift = 0.51 | Power if shift = 0.60 | Shift for 80% power |
|---|---:|---:|---:|
| 0.82, first-period changes | 71% | 84% | 0.57 |
| 0.85, first-period residual | 69% | 82% | 0.58 |
| 0.92, both marginal change SDs pooled | 61% | 75% | 0.63 |
| 1.25, wider variability | 38% | 50% | 0.86 |
| 3.27, unadjusted first-period endpoint | 10% | 12% | 2.25 |

The point is the dependence on variability and estimand. These are operating characteristics under assumptions, **not** the probability that the trial will succeed. Multiple endpoints, selection of promising pilot findings, dropout and center differences can change the picture. The raw scores are bounded integers. [Full scenario table](results/parallel_sensitivity.csv) · [analysis](adjustment.py).

## Interpretation to preserve before results

1. Read the primary contrast, absolute scores, baseline adjustment, denominator and uncertainty first. Inspect the difference in patient-relevant activities when interpreting a small average shift. A numerical signal in the ALS scale would deserve checking against the SBMA-specific scale.
2. Check the same direction at later visits and look for coherent objective changes with uncertainty. Tongue pressure and prior treatment deserve explicit preplanned handling if available. Multiple secondary analyses cannot rescue an unfavorable primary result.
3. Keep absence of evidence about the cold dexterity count separate from evidence on maximal strength. The [older trial](README.md) suggests why those can diverge.
4. Report cardiac and other adverse outcomes alongside efficacy with the exclusions and duration. Avoid extrapolating from a small, selected randomized sample to an unselected clinical population.
