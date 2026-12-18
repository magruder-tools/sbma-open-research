# Four fracture codes in 48 weeks, then 38 in 96 weeks

**B08h–i · 18 December 2026, 07:09–07:20 UTC · Post hoc, AI-assisted and preliminary.** Same Japanese clinical program as [B08d and B08g](README.md). These are coded adverse events. Several can follow one injury. Counts refer to trial phases and do not estimate a causal treatment effect.

**The later signal deserves an audit of fracture dates, reporting rules and mobility.** It persists after accounting for the longer nominal follow-up and reducing recurrent reports to people. Two facts temper the interpretation. The earlier randomized data have four fracture reporters per arm across the two trials. Within the extension, the group with more time on leuprorelin had fewer fracture codes than those newly starting. Both exposure and surveillance changed.

## Reconstructing the transition

In 06DB, 199 people received at least one injection. The 196 completers entered 07OP, 98 per original arm, and all received active drug. Of those, 184 completed extension dosing. The first 48 weeks compared leuprorelin with placebo. The 96-week extension was open label. [K107 pp. 14–17, Tables 2.7.6.3-1, -2 and disposition](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=14) and [T11 timing](../T11/METHODS.md) describe the nominal visits. Three additional participants stopped observation after completing extension dosing.

| Original sequence | First 48 weeks | Combined report | Increment after initial phase |
|---|---:|---:|---:|
| Active → active | 2 codes / 100 | 19 / 100 | 17 / 98 entrants |
| Placebo → active | 2 / 99 | 23 / 99 | 21 / 98 entrants |
| Total | **4 / 199** | **42 / 199** | **38 / 196 entrants** |

Two overlapping subtractions agree for all 14 terms. In the combined follow-up report subtract 06DB. Separately, subtract 48-week active from all active periods in the safety pools. Both give 38 despite using different definitions. The two totals of 42 have **different membership**. The first includes the initial placebo period. The active safety total instead includes two active 11DB codes. See [the bridge](results/phase_checks.csv), [source locators](README.md#sources-and-scope) and [pool definitions](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K102_1.pdf#page=9). Some transition events before a switcher's first dose were excluded from active pooling. The exact event dates remain unknown.

## Is the difference just repeated coding in a few people?

The active pool has **33 distinct fracture-coded people**. The 48-week active pool has four codes in four people. Two came from 11DB and two from 06DB. Removing 11DB leaves 31 in the active windows of 06DB/07OP. At most two of those could have fracture codes only in the first active window. Thus **29–31 people** have a code in the extension. Adding the two initially on placebo with codes gives **31–33 people** with a code at any point, as they could overlap the 31. At least 27 first appeared after the initial phase.

This depends on the documented pool nesting, stable person counting across reports and disjoint active treatment-naïve 11DB records. It cannot separate a new injury from a follow-up code. As a cross-check, the sum of person counts across terms places upper limits of 18 for the early sequence over both phases and 17 for the delayed sequence in its active phase. All eight early-sequence foot codes are in eight different people. Two are initial. Those facts imply **12–16** later fracture reporters in the continuously treated arm and **13–17** in the delayed arm. The bounds allow either ordering. [Person bounds](results/person_bounds.csv)

## What about more observation?

The illustration divides the later count by 196 entrants and two nominal 48-week spans, and the initial count by 199. Actual observation time and event-free time are unavailable.

| Code group | Earlier | Later | Later / earlier, nominally scaled |
|---|---:|---:|---:|
| All fracture terms | 4 | 38 | 4.82 |
| Fractures excluding foot | 1 | 25 | 12.69 |
| Fractures excluding foot and ankle | 1 | 21 | 10.66 |
| Other codes in injury, poisoning and procedural complications | 67 | 136 | 1.03 |
| Contusion | 22 | 55 | 1.27 |
| Joint sprain | 8 | 26 | 1.65 |
| All adverse events | 653 | 1,341 | 1.04 |

The rows overlap. A single early event makes the exclusion ratios especially unstable. Fracture counts rise more than broad recording volume. Fracture-specific ascertainment could still change. Coded contusions are an imperfect proxy for falls, and no valid per-fall denominator is available.

[All event checks](results/period_events.csv) use [K105 pp. 56 and 60](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=56), [K107 p. 49](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=49) and [K108 p. 1](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K108_1.pdf#page=1). Using administered injections as an alternative measure of observation gives a crude ratio of 4.95 (792 initial, 1,521 later). Injections include placebo in the first interval and do not imply days under observation. [Calculation](results/period_doses.csv) from [K102 Table 2.7.4.1-6](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K102_1.pdf#page=12), [06DB disposition](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=35) and [11DB disposition](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=22).

## B08h · A conditional check that tolerates repeat injuries

Suppose each person has their own probability of receiving a fracture code in a 48-week period, stable across the three nominal periods. Denote a code in the first period by F and one anywhere by A. For a given person, P(A) ≤ 3P(F) by the union bound. Because F implies A, **P(F given A) ≥ 1/3**. No independence between a person's windows is necessary.

If people are independent, condition on who ever had a code. The number already positive in the first period is stochastically at least a binomial with that many trials and probability 1/3. The probability of four or fewer is therefore at most **0.00926** using the minimum 31, and smaller at 32 or 33. This is a diagnostic of stability of the recording process. It is one-sided, one of multiple checks, selected after seeing the contrast. It is unsuitable as a confirmatory drug-safety test.

| Challenge | Result |
|---|---|
| Exclude foot codes | At least 18 people ever and one initially. Upper probability 0.00677. |
| Also exclude ankle codes | At least 16 ever and one initially. Upper probability 0.01371. |
| Compare contusions | 50 ever, 17 initially. Upper probability 0.605. |
| Allow later probability to reach 2.25 times the initial probability per person | Bound becomes 0.0194 at 31 ever. At 2.5 it is 0.0349. A ratio of 2.685 gives 0.05. |
| Two of 31 had earlier events missed or dated later | Six initially raises the bound to 0.0678. |
| Allow common reporting effects | One beta-binomial group of 31 with mean 1/3 and correlation .05 gives a tail of 0.0711. With 14 nearly equal independent groups at the same within-group correlation it is 0.0111. Both are hypothetical. |

The foot exclusion subtracts the 13 active-pool foot reporters from 31, even if they had other fracture terms too. None came from 11DB active. For ankle, two of three active-pool people are outside 11DB. The alternate probability bounds use P(A) ≤ (1 + r)P(F) for a later-window probability bounded by r times the initial probability. Time from assessment to extension dosing, variable observation, changes in mobility, treatment initiation, center effects and diagnostic practice can all violate stability. [All comparisons](results/period_person.csv) · [Reclassification](results/period_tipping.csv) · [Grouped sensitivity](results/period_clustering.csv)

**Forecast history.** A preliminary analyst saw the phase counts at 04:32–04:35. Before the detailed checks at 07:09 we expected an excess relative to other injuries even after excluding foot terms. At 07:13 the person-level test was specified with a forecast below .025 under the nominal stationarity assumption and below .05 with modest timing changes. It passed those choices and proved sensitive to shared effects. The other calculations are exploratory.

**Impact 6/10** for safety surveillance. High confidence in subtraction and the conditional argument, moderate in a change beyond observation length, low in any causal mechanism. Potential 8/10 with verified event dates, mechanisms and an independently monitored concurrent group. An audit should distinguish incident low-trauma fractures, correlated same-injury terms, phase-specific ascertainment and actual mobile time. The Japanese agency was already concerned about bone safety. Our additional question is the timing and concentration of reports.

## B08i · Where a follow-up might already exist

[ClinicalTrials.gov NCT03555578](https://clinicaltrials.gov/study/NCT03555578), also **jRCT1080223924** and **Leuprorelin-5004**, lists actual enrollment of 1,905, completion 30 April 2026 and no results posted in the [API record](https://clinicaltrials.gov/api/v2/studies/NCT03555578) checked on 18 December 2026. The primary outcomes cover adverse drug reactions and serious adverse events to one year. Some other outcomes run longer. Neither follow-up for all 1,905 nor a fracture outcome can be inferred from enrollment.

The [Japanese risk management plan, printed p. 15, PDF p. 17](https://www.pmda.go.jp/RMP/www/400256/9e20baca-b303-4141-8d57-a8a20aae6bac/400256_2499407G3030_016RMP.pdf#page=17) specifies **all events for one year** and **up to eight years for risks of particular interest**, including reduced bone density. Thus the one-year primary outcomes do not establish that all bone surveillance stopped then. Whether every traumatic fracture continued to be captured under identical rules remains unresolved. The [91-person pre/post study, abstract](https://pubmed.ncbi.nlm.nih.gov/41258507/) evaluates functional changes. It cannot supply this comparison from the abstract and its independence from the survey is unverified.

**Impact 5/10**, high confidence in the documentation, uncertain yield. The most useful first deliverable from the all-case survey would be an aggregate table of observed time, first and recurrent fractures, term-to-injury deduplication, and active solicitation at the one-year boundary. A shift to selective collection could change apparent rates even with stable biology. The study is single-exposure and would still need external comparison for causality.

**Reproduction.** Run `python3 -B src/period.py` with NumPy and SciPy, alongside the [earlier instructions](README.md#sources-and-scope). [Code](src/period.py) · [Document hashes](sources.tsv). The primary binomial upper bounds were checked separately by integer summation.
