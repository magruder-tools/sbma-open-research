# W12 | Slight and marked worsening give different answers about which scale to use

AI-assisted, preliminary · Human evidence · 18 December 2026 UTC · **Exploratory figure reanalysis**

**Keep the full rating scale when the question is whether people notice small changes.** In one Italian study, the shorter trunk-and-leg scale separated marked worsening from stability better by rank. The full scale separated **slight** worsening better. At least 10 of 31 intervals rated slightly worse showed a loss on the full scale without a loss on the shorter scale. Among 15 intervals rated much worse there could be at most three such intervals. The people contributing these intervals overlap.

This is a reason to collect both scores, ask about the omitted functions and test the two degrees of worsening separately. It does not establish a better trial endpoint, the cause of the reported worsening or a threshold for an individual.

## Source and prior interpretation

Zanovello et al. studied ambulatory patients in Padova. At the second of two visits the participant rated overall functional change as unchanged, slightly worse or much worse. There was no improvement category. The median interval was 12.9 months. The baseline group had 47 people. The two scale analyses used 80 visit pairs from 44 people.

I inspected the [journal's Figure 1A and B](https://link.springer.com/article/10.1007/s00415-026-14032-4/figures/1), [Table 2](https://link.springer.com/article/10.1007/s00415-026-14032-4/tables/2) and [full methods, sensitivity analyses and discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC13427789/). I counted marks by score level in each panel separately. The histograms reproduce the two sets of mean and median differences and the tie-corrected Kruskal–Wallis statistics to the printed precision. No links between the panels or identities of repeat contributors were available.

The authors found stronger overall statistical support for the modified scale. [The project's CO-05](https://github.com/magruder-tools/sbma-open-research/tree/main/research/clinical-outcomes#co-05--a-one-point-modified-scale-decline-barely-distinguished-subtle-deterioration) had already noted similar one-point loss rates for unchanged and slightly worse intervals on that scale. The new comparisons ask **which transition** drives the statistical evidence and whether the scales must disagree on the same intervals.

## What the two panels require

The full SBMAFRS includes 14 items. The modified score keeps the six trunk and lower-limb items, leaving out bulbar, upper-limb and respiratory items. A loss here means a decline of at least one point. We use it to check the proposed threshold, without assuming every one-point change matters.

| Global rating | Full loss | Modified loss | Full loss without modified loss |
|---|---:|---:|---:|
| Unchanged | 18/34 | 15/34 | 3–18 of 34 |
| Slightly worse | 24/31 | 14/31 | **10–17 of 31** |
| Much worse | 11/15 | 12/15 | **0–3 of 15** |

For n common intervals with f full losses and m modified losses, the last count lies between max(0, f−m) and min(f, n−m). Thus the fraction for slight worsening is at least 32% and the fraction for marked worsening is at most 20%. This separation survives either one arbitrary global-rating reassignment or shifting one plotted change per scale by one point. The bounds for unchanged intervals overlap both. These are logical limits for the displayed sample, not sampling intervals.

If the scores add as defined, omitted functions must have worsened in aggregate in each interval in the last column. These findings cannot tell us whether eating, speech or another particular activity changed. There is a small discrepancy in the reported domain contrasts discussed below. The counting argument itself uses the two plotted scores and common intervals only.

## Why the global test can favor the shorter scale

I used the pooled midranks from each plot. The Kruskal–Wallis statistic H is a scaled between-group sum of squares. It splits exactly into two pieces using the same ranks and correction for ties.

| Score | Slight versus unchanged | Much versus both other groups combined | H | Share from second comparison |
|---|---:|---:|---:|---:|
| Full | 3.803 | 1.912 | 5.715 | 33.5% |
| Modified | 1.149 | 5.456 | 6.605 | 82.6% |

The split depends on the choice of comparisons. It answers a question about the observed overall statistic. It provides no independent P values.

A second view compares all pairs of intervals across two ratings. AUC here is the fraction in which the interval rated worse has the more negative score change, with half credit for ties. It ranges from zero to one, with 0.5 indicating no ordering on average.

| Comparison | Full AUC | Modified AUC |
|---|---:|---:|
| Slightly worse versus unchanged | **0.640** | 0.572 |
| Much worse versus unchanged | 0.675 | **0.725** |
| Much worse versus slightly worse | 0.545 | 0.643 |
| Either degree of worsening versus unchanged | 0.651 | 0.622 |

If the observed distributions stayed fixed and the fraction of much-worse intervals among all worsened intervals varied, the last row would favor the shorter scale above a fraction of about **58%**. The observed fraction was 15/46. This is an arithmetic illustration of case mix, with no validated crossover for future studies.

## How easy is it to change the answer?

* **One score or one label.** All possible one-point shifts to one interval per scale preserved the direction of the first two AUC comparisons. Allowing a single interval to move to another global rating preserved the slight-worsening ordering but could erase the much-worse ordering. These checks do not address correlated error across several visits.
* **Threshold choice.** For the full scale, a one-point rule flags 24/31 slightly worse intervals and 18/34 unchanged intervals. With that same rate of flagging unchanged intervals, the highest expected fraction of slightly worse intervals flagged by **any** monotone rule on the modified score is 66.2%, versus the full score's 77.4%. This upper bound even allows random mixtures of thresholds. It is computed from the upper boundary of all plotted detection rates against unchanged rates. Flagging 18 of 34 unchanged intervals is a substantial cost. The full score does not dominate at every possible rate.
* **Tail influence.** The modified score's mean difference for slight worsening versus unchanged is −0.527. Limiting every loss to two points, the largest observed loss in the unchanged group, leaves −0.236. About 55% of the contrast came from the portion of five losses beyond that limit. Capping was chosen after seeing the data and is not recommended as a scoring change.
* **Dependence and selection.** These are repeated intervals in one ambulatory cohort with a three-level retrospective anchor. The authors also analyzed one interval per person and used models accounting for repetition. Those analyses support an overall gradient for the modified score. They do not supply paired discrimination for slight worsening alone. We lack the membership data to estimate patient-level uncertainty or test whether the observed difference generalizes.
* **Additivity.** Table 2's five domain differences sum to −1.10 versus −1.13 for the full score in slight worsening and −1.43 versus −1.46 in marked worsening. Six rounding allowances of 0.005 can reach 0.03 only at an exact tie in every cell. Differences of integer means with denominators 34 and 31, or 34 and 15, cannot sit on those ties. Enumerating aggregate sums shows that one point in an entire group sum could account for the mismatch of the printed means. Different scoring or analysis sets would change this calculation. Do not allocate the discrepancy to a particular function.

## Decision and audit trail

**Current impact 6/10.** High confidence in the arithmetic conditional on the figure counts and shared intervals. Low confidence in superiority outside this sample. A study choosing the modified score for sensitivity to average decline can still collect all 14 items and prespecify a distinct analysis for slight patient-reported deterioration.

**Potential 7/10** if an independent cohort confirms that the difference matters at useful rates of flagging stable intervals. The most informative next table would cross-tabulate the two changes against the global rating using one prespecified interval per participant. Include an improvement option, keep mild and marked changes separate, and report which omitted activities worsened. Evaluate by person in a new cohort before choosing a threshold.

All times below are UTC on December 18. These were sequential checks in the same source.

* **03:12:13, W12.** Noticed the domain discrepancy and predicted failure of exact additivity under integer scoring. Confirmed for both printed contrasts.
* **03:13:22, W12b.** Before viewing the figure I expected unchanged and slightly worse medians of zero on both scores. Both were zero for the modified score and −1 for the full scale. The journal image corrected a preliminary low-resolution reading of 16 modified losses in unchanged intervals to 15, agreeing with CO-05.
* **03:14:40, W12c.** After seeing the high-resolution panels I predicted the differing rank directions, the minimum ten discordant slight intervals and substantial tail influence. All were borne out by grouped counts.
* **03:16:53, W12d.** After looking at AUC, I expected over 80% of modified H and under half of full H from the marked-versus-rest comparison. Both held.
* **03:17:21, W12e.** Predicted robustness of the two rankings to one-point scoring changes. Both held. Label changes were more disruptive.
* **03:19:18, W12f.** Predicted the full score's best monotone threshold performance for slight worsening would match or exceed the modified score at every unchanged-group rate. This failed at very high rates, including 28–31 of 34 unchanged intervals flagged.

[Code with separate aggregate histograms](anchors.py) · [Expected output](anchors-results.txt). Run `python3 -B anchors.py` with Python 3.10+ and the standard library.
