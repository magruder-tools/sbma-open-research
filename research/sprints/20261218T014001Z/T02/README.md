# T02 · Half the wearable baselines were already unavailable

**18 December 2026 UTC · AI-assisted, preliminary aggregate analysis.** The most useful next step for this trial is to audit the time available to establish a wearable baseline. Start by counting how many people actually had 15 possible days of observation before treatment.

In PIONEER KD, **53 of 54 participants completed the study, yet only 23 contributed to the posted final comparison for each of four wearable activity measures**. Already at baseline just 27 had a value for each. The clinic six-minute walk had 52 final changes. Endpoint-specific denominators in the results registry tell a different story from overall trial retention.

## What the counts establish

| Measure | Placebo baseline → final n | Active baseline → final n | Final coverage per 54 |
|---|---:|---:|---:|
| Each of four wearable movement measures | 14 → 13 | 13 → 10 | 23 (42.6%) |
| Wearable breathing rate | 13 → 12 | 12 → 10 | 22 (40.7%) |
| Each clinic walk, two and six minutes | 26 → 25 | 28 → 27 | 52 (96.3%) |

[ClinicalTrials.gov NCT06411912 results](https://clinicaltrials.gov/study/NCT06411912?tab=results), participant flow and outcomes 5, 6 and 8–12. The [direct API](https://clinicaltrials.gov/api/v2/studies/NCT06411912) has the denominators under each outcome's **classes**, with separate counts for each arm. Equal denominators across measures do not identify the same people. The trial, protocol and EU summary describe a single cohort.

If each final change requires a measured baseline from the corresponding row, **27 of 31 unavailable comparisons (87%)** already lacked a reported baseline. For each movement measure separately, 23/27 baseline contributors then have a final change. If the registry used imputation, adjusted estimates or differing analysis sets, those fractions need confirmation. The count contrast itself survives without that assumption. Missing here means unavailable in the posted row. The actual number of device-days collected is unknown.

**A design explanation worth testing.** The registry analysis-population note requires at least 16 hours of wear per valid day and at least 15 valid days per period. Baseline spans days −28 to −1, with final monitoring on days 331–360. The [v11 protocol](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=17), Table 1 pp. 17–19 and footnote h, permits screening as late as day −1. The [public participant guide](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/4c2978d2-3d94-4b2a-89e6-8f161a660289/download) v3, pp. 1–3, assigns the nondominant-wrist monitor at screening, with 24-hour use beginning after the visit. Someone starting on day −14 or later cannot supply 15 pre-dose dates under that schedule. Even day −15 can fall short if the first day misses the hours rule. Dates of actual starts, earlier guide versions, valid-day counts, missingness reasons and processing details remain unknown. Between zero and all 27 absent baselines might reflect scheduling.

## A second SBMA trial offers a useful comparison

[Shrader et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4531056/), Methods under Outcomes, Results under Patient characteristics, Figure 1 and Table 2 Actical row, report first and last 10-day windows, with ≥6 days of activity data in each. The analysis includes 20 exercise and 23 stretching participants, **43/54 entrants (79.6%)**, including 43 of 50 completers. The paper distinguishes 61 screened from 54 entering. The [NIH registry](https://clinicaltrials.gov/study/NCT01369901) lists actual enrollment of 61. The [EU PIONEER summary](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download) v1 pp. 7–8 gives 63 screened, 54 randomized and 53 completed. Using both screened denominators yields 43/61 versus 23/63. These are separate trials. The early NIH period was inside the trial, unlike a strictly pre-dose window. The devices, outcomes, follow-up lengths (12 weeks vs about a year), sites, populations, daily wear rules and opportunities for data collection differ. This cannot isolate the effect of requiring six vs 15 days.

## What happened to the activity prediction?

The project already described the small placebo walk change in CO-02. I predicted peak cadence would be the most responsive of four movement measures. **That prediction failed on the point estimates.** Across selected placebo observations, decreases in non-sedentary time and the upper percentile of activity counts were larger on this standardized scale. All four separate placebo intervals include zero. A 95th percentile of six-minute activity windows is a count summary from free living, distinct from distance during a clinic walk.

| Placebo measure | Posted last change | Approximate marginal 95% interval | Mean change / SD of changes |
|---|---:|---:|---:|
| Non-sedentary time, minutes | −19.57 | −40.75 to +1.61 | −0.558 |
| 95th percentile, activity counts per six-minute window | −1,517.7 | −3,271.6 to +236.2 | −0.523 |
| Maximum walking bout, units labeled minutes | +17.12 | −61.44 to +95.68 | +0.132 |
| Peak 95th percentile cadence, steps/min | −2.38 | −7.44 to +2.68 | −0.284 |
| Clinic six-minute walk, meters | −4.60 | −20.66 to +11.46 | −0.118 |

These use the outcome titles, negative values and posted mean and standard deviation fields to read the last rows as unadjusted changes. The class labels alone omit the word “change.” The intervals assume ordinary independent participants with approximately normal changes within each endpoint. The small selected groups, multiple correlated measures, unknown paired covariance, processing and wear differences preclude an endpoint ranking. The [EU summary](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download) pp. 5 and 8 describes a baseline-adjusted repeated-measures analysis and no multiplicity adjustment for secondary outcomes. The descriptive rows do not reproduce that model or estimate a drug effect.

## Two post hoc checks that can change interpretation

**1. Could wear duration matter?** If non-sedentary minutes are unnormalized daily averages, a drop in observed time can reduce the duration without a change in the aggregate fraction of wear time classified as active. For a baseline of 20 observed hours, the posted placebo mean shift is compatible at the level of means with **94–115 fewer observed minutes per day** at follow-up. Both endpoints can clear the 16-hour filter. The corresponding active-arm range is 153–225 minutes. These are hypothetical exposure differences, with no evidence they happened. Wear-normalized outputs, comparable wake windows or actual exposure data could refute this explanation. Missing changes could also matter. Among the 13 unmeasured placebo participants a hypothetical mean change of +19.57 minutes would offset the reported mean decrease among the 13 measured, if all changes were definable.

Let the baseline n, mean and sample SD be b, m and s. If n people contribute raw changes, their baseline mean B lies in m ± s√[(b−1)(b−n)/(bn)], intersected with [0, bm/n] for nonnegative observations. This follows by bounding the between-subset sum of squares by the total. The placebo interval is 204.83–249.66 minutes. For a mean change d, the relative drop in exposure preserving the ratio of the two group means is −d/B. This checks feasibility for the means only and uses no patient-level assumptions about the relation between wear and activity within people.

**2. Can a maximum bout be read as part of a typical day's non-sedentary time?** Suppose the same people, valid days and averaging weights are used, and each day's longest walking bout is contained within that day's non-sedentary minutes. Then each person's two nonnegative summaries satisfy bout ≤ non-sedentary, so both their means and mean squares must be ordered that way. Outcome 10 compared with outcome 8 violates the mean-square requirement in **both** arms.

| Baseline | Bout mean | Non-sedentary mean | Bout mean square | Non-sedentary mean square |
|---|---:|---:|---:|---:|
| Placebo, n=14 | 268.035 | 231.824 | 126,414 | 63,217 |
| Active, n=13 | 184.349 | 262.087 | 82,093 | 76,882 |

For an unweighted mean m and sample SD s, mean square = m² + (b−1)s²/b. Both gaps survive half a unit of rounding at the printed precision and either SD divisor. The largest bout summary in each group must reach at least the ratio of mean square to mean, conservatively 471.6 and 445.3 in the posted units. This follows from x² ≤ max(x)·x for x ≥ 0. It is **not evidence of continuous seven-hour walks**. A window-wide maximum compared with a daily average, distinct algorithms for movement and sedentary behavior, different people or different units could each break the assumed ordering. No alternate unit was verified. Baseline peak 95th percentile cadence of 168.637 and 166.144 steps/min likewise cannot be interpreted as typical walking pace without an epoch, activity filter and aggregation rule.

## Smallest useful next release

Report numbers by days available before dosing, device-start timing, valid days, hours worn and processing exclusions, then paired availability at follow-up. In a blinded analysis, replay the daily flags at candidate thresholds such as 6, 10 and 15 days and report both coverage and split-window stability. Check any less restrictive rule against a long-window reference on independent days. Specify units, whether the bout maximum is daily or across a period, which days and epochs enter each percentile, and whether activity minutes are adjusted for observed wear. Keep the prespecified analysis separate from exploratory reprocessing.

**Current impact 5/10.** Trial designers can check baseline feasibility before interpreting a low-yield endpoint. **Confidence is high** in the posted counts and conditional arithmetic, low in the cause of missingness, wear changes and comparative responsiveness. **Potential impact 7/10** if a repeated analysis validates a higher-coverage rule without loss of stability or systematic severity bias.

## Timing and reproduction

All times are UTC on 18 December 2026. At 01:45:01 the four-metric forecast and lower-capture prediction were recorded after reading outcome definitions and the known clinic comparison, before checking wearable values. At 01:45:42 the first result refuted the predicted leader. At 01:48:26 the shorter-window comparison was predicted before inspecting the NIH outcomes. At 01:48:49 the higher NIH proportion was confirmed. At 01:50:06 the post hoc mean-square check was recorded. The participant guide was inspected by 01:51:53. The wear sensitivity calculation was developed after viewing these values. All sources above were inspected directly. Exact-term ClinicalTrials.gov outcome searches for “maximum walking bout duration” and “peak 95th percentile cadence” returned only PIONEER on this check. A targeted Europe PMC search gave no equivalent device definition in SBMA. No claim of exhaustive retrieval.

Run `python3 reproduce.py` from this folder (Python 3.9+, standard library). Inputs are [registry aggregates](pioneer.csv) and [cohort counts](cohorts.csv). The optional `python3 reproduce.py --check-source` fetches and verifies the live registry fields. Output includes [coverage](coverage.csv), [all arm margins](margins.csv), [wear assumptions](wear_sensitivity.csv) and [moment checks](nesting.csv). The script includes both arms and displays breathing rate separately for transparency. No participant records were used.
