# B08a · When people with SBMA lose balance, what distinguishes a fall from a recovery?

*18 December 2026 · Exploratory, AI-assisted analysis of a UK survey. No participant records were reconstructed.*

**04:06 UTC, verified 07:04 UTC · Impact 5/10** for rehabilitation researchers deciding which episodes to record. High confidence in the conditional arithmetic and low confidence in any causal explanation. Potential 7/10 if prospective same-activity comparisons reveal a modifiable difference in recovery.

A change in **who answered** cannot by itself explain why respondents more often described weakness after falls and loss of balance after near-falls. A change in **what people were doing** could explain both differences. The missing measurement is a joint account of activity, perceived trigger and recovery for the same person.

[Lee et al., Physiotherapy Research International, 2026](https://doi.org/10.1002/pri.70342) surveyed 61 adults with genetically confirmed spinal and bulbar muscular atrophy (SBMA). Figures [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13548335/#pri70342-fig-0001) and [2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13548335/#pri70342-fig-0002), Table 1, Survey Tool, Data Analysis and Results supply the inputs. These are subjective accounts of up to three remembered falls and three remembered near-falls. The authors distinguish participant and event summaries.

## What survives equal weighting of people

There were 55 fallers and 51 people reporting near-falls. None of the six non-fallers reported a near-fall, so the 51 form a subset of the 55. They described 153 near-falls, exhausting their three slots each. The four additional fallers can account for at most 12 of the 153 reported falls.

| Primary perceived cause | Fall descriptions | Near-fall descriptions | Range for the mean difference across the same 51 people, fall minus near-fall |
|---|---:|---:|---:|
| Muscle weakness | 68/153 | 38/153 | +11.76 to +27.45 percentage points |
| Loss of balance | 26/153 | 54/153 | −26.14 to −10.46 points |
| Tripping | 28/153 | 34/153 | −11.76 to +3.92 points |
| Fatigue | 17/153 | 10/153 | −3.27 to +12.42 points |

Each percentage in Figures 1c and 2c corresponds to a unique integer at the stated precision. These are **bounds on a descriptive mean**, with no independence assumption about reports. They do not show that most people changed their label, identify a fracture hazard, or estimate the probability that a stumble of a given type became a fall.

**Derivation.** Give each person equal weight by taking their own fraction of described falls bearing a label, then averaging these fractions. Write f for the label’s count in 153 falls and m for the total descriptions from the four extra fallers. For the 51 people, m is also the number of unused fall slots. For a person with x labels in d descriptions, 1 ≤ d ≤ 3, the equal-weight numerator 3x/d is between x and x + (3−d). Thus its sum is between f−m and f+m, with m ≤ 12. Divide by 153 and subtract the known near-fall fraction. No reports are imputed. If a faller had no completed fall description, the injury breakdown in Results permits at most one such person. A 50-person sensitivity leaves both directions intact. Even under the main interpretation only six people in each direction are guaranteed by the mean bounds.

## A concrete way the apparent mechanism can disappear

The paper publishes activities and perceived causes separately. Consider the three activities with the largest positive count differences in falls versus near-falls, selected **after** reading the results.

| Recorded activity | Falls | Near-falls |
|---|---:|---:|
| Walking | 76 | 49 |
| Turning | 22 | 9 |
| Reaching or bending, called reaching for near-falls | 27 | 8 |
| Combined | 125 | 66 |
| Everything else, including an unresolved residual | 28 | 87 |

Figure 2b and its Results paragraph list near-fall activity percentages accounting for **142 of 153** descriptions at the stated denominator. The other 11 lack a clear category if activities are mutually exclusive. We first keep them outside the selected group and then move up to 11 into it. The fall activities and both primary-cause panels each account for all 153.

A possible **aggregate counterexample**, constructed to test identifiability, follows. The interior cells were never published. They reproduce the pooled activity and cause margins above while **both perceived-cause differences reverse within each activity group**.

| Activity group and outcome | Records | Weakness | Loss of balance | Remaining labels |
|---|---:|---:|---:|---:|
| Three selected activities, fall | 125 | 68 (54.4%) | 10 (8.0%) | 47 |
| Three selected activities, near-fall | 66 | 36 (54.5%) | 5 (7.6%) | 25 |
| Other, fall | 28 | 0 (0%) | 16 (57.1%) | 12 |
| Other, near-fall | 87 | 2 (2.3%) | 49 (56.3%) | 36 |

This is a demanding alternative. All 56 strict integer reversals for this split put every weakness-labelled fall in the selected activities. One such fall outside those activities would rule out these strict reversals. They remain possible with up to two of the 11 unresolved near-fall records moved into the selected group. More complex mixtures remain possible. This is a check on pooled event margins, without estimating conditional associations within any individual.

**How large would the activity effect need to be?** Assume the same label probabilities for falls and near-falls within each of the two groups. A probability of weakness of 53.75% in the selected group and 2.90% elsewhere, together with balance probabilities of 8.31% and 55.77%, reproduces both pairs of marginal counts in expectation. These probabilities are illustrative. Their contrast is large. They fit the two labels of interest and a pooled remainder. They are not an empirical model of every individual label.

For each label, the difference in counts is 59 times the difference in its two activity probabilities. More generally, after harmonizing activities as in [activity.csv](results/activity.csv), the positive differences in activity counts sum to 59, the negative ones to −59. Thus for any shared set of activity-specific probabilities the label difference cannot exceed 59 times their range. Explaining the entire difference through activity in this model requires at least **30/59 = 50.8 percentage points** of variation for weakness and **28/59 = 47.5 points** for balance loss. Walking versus all else alone has a count difference of 27, too small for either label. The two-group probability example remains feasible if up to three unresolved near-falls are moved into the selected activities. A fourth forces a negative probability for weakness elsewhere.

## Two limits on interpreting remembered events

* **Frequency and coverage.** Forty-two frequent fallers reported at least monthly falls. If that means at least 12 in the year, they experienced at least 504 but could describe at most 126. At least 27 of the 153 descriptions must then come from the other fallers. Under those assumptions, at most 153/531 = **28.8%** of all falls were described. Taking the daily and weekly bins literally gives 153/1,324 = **11.6%**. The frequency bins were estimates. Neither fraction is an observed capture rate. Three fractures in 153 described falls cannot be transported as a per-fall fracture probability.
* **Recall window.** Seven respondents selected annual near-falls, yet 51 × 3 near-fall descriptions leave no empty slots. Table 1 asks for the last three remembered events, while Methods mentions 12 months. Approximate frequencies or different effective recall windows could reconcile these statements. Changing up to 14 near-fall labels, equivalent to two extra descriptions for each of the seven, leaves the mean contrasts at least +2.61 points for weakness and −1.31 for balance in the stated directions. With another three changes from the six-month group the balance contrast can disappear. This scenario leaves the fall reports unchanged.

## What is worth measuring next

In Survey Tool the near-fall definition itself invokes loss of balance. Free-text coding assigned one main cause, with knees buckling or legs giving way coded as weakness and generic instability as balance loss. The outcome is known at recall. These features could influence attribution even at the same activity.

A small [force-platform study, n=7, abstract](https://pubmed.ncbi.nlm.nih.gov/31026532/) linked quiet-stance impairment to reduced proprioception, while [Shrader et al., 50 ambulatory men, Methods and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12195735/) found associations between prospectively recorded falls, right ankle plantar-flexor weakness, mobility and endurance. The latter was a secondary analysis of an exercise study. These studies make motor and sensory explanations plausible. Neither cross-tabulates the same people’s episodes by trigger, activity and recovery.

The most informative existing-data check would be a deidentified aggregate activity-by-cause table for each outcome, with the 11-record residual clarified and within-person estimates reported separately. For future observations, use the same neutral questions for both outcomes. Record activity, first physical event, support or aid, whether the person recovered, injury and observation time. Count all episodes or document an explicit sampling rule. Restrict the key comparison to the same person and activity. If the weakness contrast vanishes, activity or labeling gains support. If observed leg buckling still distinguishes non-recovery from recovery under comparable conditions, a biomechanical explanation becomes more credible. No intervention or individual risk rule follows from the current margins.

[B08e–f · Why did nearly everyone describe an injury?](injury.md)

## Reproduction

Run `python3 src/recall.py` with Python 3.9+ to regenerate [eight aggregate tables](results). [Source hashes](source_hashes.tsv) include both public figure files. Their repository filenames run in reverse figure order. [Forecast log](forecasts.md) records that the label and activity tests were developed after viewing the margins. [Outcome notes](outcomes.md) retain discarded alternatives.
