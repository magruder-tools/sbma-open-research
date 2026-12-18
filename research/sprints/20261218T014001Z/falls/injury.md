# Why did nearly everyone describe an injury?

**B08e–f · 18 December 2026, 07:04–07:08 UTC · AI-assisted. Exploratory check of a published survey, no individual records.**

A UK survey recorded injuries in **84 of 153 remembered falls**. Yet **54 of the 55 fallers** recalled at least one injury. Even if the three-report cap is built into the calculation, that many people reporting an injury is unusual under simple event sampling. A modest preference for including one memorable injury could make a large difference. A study that needs a per-fall injury rate should count all falls prospectively and record gaps in observation.

## What the survey actually measured

[Lee et al., 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13548335/) Table 1, Survey Tool, Data Analysis, Results paragraph beginning “All participants provided age data,” and Figs. 1a–b and 2d were inspected. The survey asks about the last three falls the person remembers. The 12-month frequency bands and the remembered event descriptions may have different effective time windows.

| Fall frequency | People | With 0, 1, 2, 3 injured falls among descriptions | Total injured reports | Possible completed reports |
|---|---:|---|---:|---:|
| Monthly or more | 42 | 0, 17, 22, 3 | 70 | 114–126 |
| Less often | 13 | 1, 10, 2, 0 | 14 | 27–39 |
| Total | 55 | 1, 27, 24, 3 | 84 | 153 |

Fig. 1b independently adds to the same total within the same survey, with 59 bruises, 22 sprains or strains, 3 fractures and 69 reports of no injury. The paper correctly distinguishes recalled injuries from all injuries during the year. The last column follows just from the number of people, the three-event ceiling and the 153 descriptions. The injury fraction among described events is therefore **3.70 to 25.51 percentage points higher** in frequent fallers. The comparison is descriptive. The 11 people in the half-year band and two in the annual band imply 24 falls if those frequencies were exact, below even the minimum 27 descriptions. Approximate frequencies or different windows matter.

## B08e · Exact conditional check

After seeing the margins, we predicted that the probability of ≥54 with any injury under random allocation would be below .05 for every allowable pattern of responses. The check was specified at 07:04 and evaluated at 07:05. The statistic was chosen after seeing the unusual result. These are diagnostic probabilities, with no multiplicity adjustment or claim of confirmatory evidence.

First fix the number of filled slots per person. Randomly place exactly 84 injury labels among the 153 slots, all subsets equally likely. A person with d reports contributes the polynomial **z + Σ C(d,j)xʲ** for j from 1 to d. The power of x counts injured reports and z counts people with none. For d=0 the factor is z. Sum coefficients at x⁸⁴ for z⁰ and z¹ and divide by C(153,84). An independent inclusion–exclusion calculation checked both coefficients. For frequency-specific probabilities multiply the two conditional distributions, fixing 70 and 14 labels. All 210 compatible combinations of completion counts by frequency were enumerated, allowing the only person with no recorded injury to have supplied zero reports. Requiring at least one from everyone leaves 140 combinations with the same upper bounds.

| Question | Largest probability or range across possible patterns |
|---|---:|
| Expected number with any injury | 47.61 to 48.73 |
| At least 54 with any, pooled | 0.002082 |
| At least 54 with any, conditioning on frequency group | 0.000977 |
| At least 53, same 84 injured reports, pooled | 0.01415 |
| At least 53, removing one injury from the 84, same 153 slots | 0.01026 |

The last two stress tests reuse the original feasible completion patterns. The table rounds probability upper limits upward. [All patterns](results/occupancy.csv) · [Bounds](results/occupancy_bounds.csv)

## B08f · Can reporting differences explain it?

At 07:05, after the first result, we predicted that focusing on complete responders could ease the discrepancy. The 07:07 calculations qualify the initial result.

* Only **43–49** people necessarily filled all three slots. Looking at the three-report group alone, the chance of at least its observed number with any injury can reach **0.0676**. The claim that every possible subset looks unusual would fail.
* Across all **3,691** compatible aggregate cross-tabulations of number of completed reports and number with injury by frequency group, let the injury probability vary arbitrarily with number of reports. Within each completion class condition on that class’s injury total. The probability of ≥54 with an injury over the whole sample is then at most **0.01264**. Conditioning separately within frequency groups as well gives at most **0.01195**.
* As two examples of shared risk, let each person's probability be drawn independently from a beta distribution with parameters (5,4) or (1,1), followed by independent events given that probability. These give within-person correlations of 0.10 and 0.33. Weight each factor's coefficient for j by the corresponding beta mixture and again condition on injury totals by response count. Both give smaller upper limits than equal-risk allocation. These examples do not exhaust behavior, selection or dependence.
* In a different model, give an allocation with h people reporting any injury weight proportional to λʰ, fixing the total of 84. At λ = 1 this is the pooled calculation. At λ = 4 the chance of ≥54 ranges from **0.044 to 0.230**. A factor of **2.13 to 4.21** per additional person covered brings the chance to .05, depending on completion pattern. This is a sensitivity parameter, with no estimate of real recall odds. Responding to the survey, which events come to mind, and a change in activity after injury could all affect the spread of reports.

[Challenge results](results/occupancy_challenge.csv). None of these comparisons tests the truth of a person's account. They challenge treating the reports as a random sample of everyday falls.

## Recovery deserves a denominator too

Fig. 2d gives 46 near-falls involving grabbing a stable surface, 13 holding another person and 30 using an aid. If the listed strategies are exhaustive and coded once per event, these account for 89 of 153 descriptions. Exactly 51 people gave three reports each. At least **30** people therefore mention one of these strategies and at least **19** mention one on two or more occasions, since 51 single mentions leave 38 more, at most two extra per person. Excluding walking aids leaves lower bounds of 20 and 4. These are bounds on descriptions. A reported strategy does not prove it prevented a fall. [All bounds](results/support_bounds.csv)

**Impact 5/10 each.** High confidence in the arithmetic and low in the mechanism. For an outcome study, pair frequent, neutral event capture with an end-of-period recall question and separately code support, first loss of balance, injury and subsequent changes in mobility. Record weeks with zero events and weeks without observation. Compare recovery within activity and person. [Shrader et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12195735/), Methods on the 12-week exercise study NCT01369901, already demonstrate weekly calls in SBMA. Their statement about fractures and injuries requiring hospitalization or withdrawal does not count every bruise. A matched comparison of recalled and prospective events would justify raising this to 7/10 if endpoint rankings changed.

## Reproduction

From this directory, use Python 3.9+ with the standard library. The [survey inputs and coverage assumptions](README.md) and [source hashes](source_hashes.tsv) are shared with B08a. Only aggregate hypothetical margins are enumerated.

```sh
python3 -B src/occupancy.py
python3 -B src/occupancy_challenge.py
```

[First calculation](src/occupancy.py) · [Stratification and alternatives](src/occupancy_challenge.py)
