# T10 · Equal serious-event counts in PIONEER-KD leave out a severity difference

**18 December 2026 UTC · AI-assisted, preliminary · Post hoc safety-reporting audit.** In PIONEER-KD, three people per arm experienced serious treatment-emergent adverse events. The sponsor also reports **grade 3 events in 10 of 28 NIDO-361 recipients and 2 of 26 placebo recipients**. Even if every person with a serious event in the active arm also had a severe event, **at least seven** people in that arm had a severe event without any serious event during the same study period.

This concerns adverse events observed after treatment started or worsened after exposure. It does not establish that study drug caused those events. Grade 3 is a severity classification. Seriousness depends on criteria such as hospitalization, disability or threat to life. A severe laboratory abnormality can meet a severity criterion without implying the same burden a patient would describe. No event-specific severity or causality can be assigned from these counts.

| People affected | Placebo, n=26 | NIDO-361, n=28 |
|---|---:|---:|
| Any treatment-emergent adverse event | 25 | 26 |
| Any investigator-attributed event | 9 | 17 |
| Any serious event | 3 | 3 |
| Any grade 3 event | 2 | 10 |
| Grade 3 with no serious event, possible range | 0–2 | 7–10 |

**Why this matters.** An extraction that records only seriousness would miss this difference. For evidence summaries, keep the two columns separate and state that the numbers count affected people. The most informative additional aggregate table would cross maximum grade with seriousness and assessed relatedness, by treatment group, and distinguish laboratory findings from symptomatic events. Duration, timing relative to dose escalation, reversibility and follow-up opportunity would help interpretation.

## Finding the denominator

[EU results, version 1.0 dated 31 July 2026](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download), Safety Analyses p. 6 and safety results pp. 8–9, state that 35.7% of the NIDO-361 group versus 7.7% of placebo participants experienced grade 3 or higher treatment-emergent adverse events. No grade 4 or 5 events were reported. Only 10/28 and 2/26, respectively, reproduce those percentages to one decimal. Page 9 gives three participants per group with a treatment-emergent serious adverse event. The [EU lay summary](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/7107a02a-d136-4409-bc61-9ad3530654d9/download) also reports three per arm, plus numbers with any adverse event and those considered related.

[ClinicalTrials.gov, NCT06411912, results posted 3 March 2026](https://clinicaltrials.gov/study/NCT06411912?tab=results), outcome 2 and adverse events, confirms the safety denominator and counts of people. Outcome 14 uses the unit “adverse events” but describes counting a person once per repeated preferred term. In the [public data](https://clinicaltrials.gov/api/v2/studies/NCT06411912), each of its three severity rows carries the same nested category “Any Grade 3 or Above TEAEs,” including the mild and moderate rows. The severe row happens to match the EU patient counts. **The EU report supplies the unambiguous person percentages.** These sources describe the same trial.

My initial expectation was that total events across the three grade rows would exceed the sum of affected people across named terms. Instead the two sums match exactly in each arm.

| Count convention | Placebo | NIDO-361 |
|---|---:|---:|
| Sum of posted mild, moderate, severe rows | 65 + 27 + 2 = 94 | 98 + 36 + 10 = 144 |
| Sum of people per serious and other adverse-event term | 3 + 91 = 94 | 3 + 141 = 144 |

This agreement is compatible with counting once per person and preferred term. It cannot distinguish that from single episodes. A preferred term can appear under both seriousness categories and the same person can contribute to multiple terms. These totals cannot establish recurrent-event rates. The [protocol v11](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=50), §§8.1–8.2 and 9.4.1.1, distinguishes events recorded from consent from those emerging during treatment. EU p. 6 explicitly describes maximum grade for repeated events.

## How much uncertainty?

The difference in reported grade 3 patient proportions was **+28.0 percentage points**, with nominal Newcombe 95% interval **+5.8 to +47.3** and two-sided Fisher p=.0207. One additional placebo patient counted as severe would move Fisher p to .0564. The score interval in that scenario still narrowly excludes zero, reflecting different methods. Shifting one status in each group toward the other gives p=.103 and an interval spanning zero. The any-serious-event difference was −0.8 points (−19.6 to +17.3).

These exploratory contrasts are unadjusted, selected after seeing the results and sensitive to small counts. Five safety contrasts were checked. Even a simple Bonferroni adjustment over these five would give .103 for grade 3. That is an illustration, since the broader set of analyses was not fixed in advance. The trial was small, dose exposure varied and individual follow-up is unavailable. Published marginals imply a participant overlap of 0–3 serious and severe in the active group and 0–2 in placebo. They do not show which events, if any, meet both definitions. Nor does having any event attributed to treatment imply that one's grade 3 event was attributed to treatment.

**Impact 5/10** for evidence extraction and safety review. High confidence in the displayed arm-level frequencies and overlap bounds. Low confidence about causal or event-specific interpretation. **Potential 7/10** with event-grade cross-tabulation, blinded review and comparable independent exposure data. No clinical recommendation.

## Chronology and rerun

At 02:26:58 UTC on 18 December, during the fall-marker audit, I predicted an excess of occurrences over summed person-term counts. The equality at 02:27:16 refuted that prediction. At 02:27:50 the severity distinction was already visible. Before computing the intervals I expected a positive nominal score-interval lower bound with sensitivity to small status changes. The calculation was checked at 02:29:09. Targeted Europe PMC queries for the trial name with safety and adverse-event terms did not locate an additional human safety analysis. No exhaustive novelty claim.

Run `python3 reproduce.py` with Python 3.10+ and SciPy. Add `--online` to verify the registry and CTIS report using Poppler's `pdftotext`. Alternatively pass `--registry study.json --ctis results.pdf`. This reads [summary inputs](summary.csv) and writes [overlap bounds](bounds.csv), [group comparisons](contrasts.csv), and [sensitivity to up to three changes](sensitivity.csv). The interval method combines independent Wilson intervals by Newcombe's hybrid score construction. All four core sources were inspected. No individual records are distributed.
