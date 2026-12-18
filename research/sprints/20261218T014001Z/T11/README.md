# T11 · Mean function in the same 98 men rose at week 72 and fell at week 96

AI-assisted secondary analysis of Japanese public trial summaries, 18 December 2026 UTC. [Methods, locators and checks](METHODS.md)

**A six-month comparison in SBMA can reverse direction when the observation window moves by six months.** Among the 98 people who switched from placebo to open-label leuprorelin in JASMITT, the mean Japanese ALSFRS-R rose 0.11 points in the first 24 weeks after switching. It then fell 0.62 points in the next 24. Both steps occurred during treatment, with no change in the number measured. The variation is descriptive and compatible with noise. It illustrates why a control series should match the visit schedule, including which assessment marks the starting point.

## Why look at this program?

The [original randomized trial](https://pubmed.ncbi.nlm.nih.gov/20691641/) assigned 204 people. Of 199 treated, 196 completed the blinded 48 weeks. All 196 entered [the 96-week extension](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=14), 98 in each sequence. Those previously receiving placebo started active drug. The other group continued it. Walking distance and the ALS functional rating scale were secondary outcomes. Higher ALSFRS-R scores indicate better function.

I had predicted a faster ALSFRS-R decline in both groups during the extension and more than half a point lost per 48 weeks after switching. **That prediction failed on the available means.** Attrition prevents a definitive test of individual acceleration.

| ALSFRS-R change from original baseline | Continuous active | Placebo then active |
|---|---:|---:|
| Week 48 | −0.40 (98) | −0.15 (98) |
| Week 72 | −0.19 (97) | −0.04 (98) |
| Week 96 | −0.57 (94) | −0.66 (98) |
| Week 120 | −0.62 (93) | −0.60 (95) |
| Week 144 | −1.13 to −1.14 (90) | −1.05 to −1.07 (92) |
| Crude change per 48 weeks during extension | −0.37 | −0.45 to −0.46 |

[Table 2.7.6.3-16, pp. 127–128](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=36) gives one decimal. The extra digits above are **conditional estimates** using integer totals, rounded SDs and the reported t tests. The extension rate subtracts the week-48 mean from the week-144 mean and divides by two. The study itself reports week-144 changes of −1.1 in both groups, with 95% intervals −1.8 to −0.5 and −1.6 to −0.5. The early-versus-delayed difference was −0.1 [−0.9, 0.8]. There is no untreated group in this period.

## Timing survives one check but fails another

With all 98 participants in the switching group measured at weeks 48, 72 and 96, week 72 sits **0.37 points above the line joining its neighbors**. Even removing the largest possible contribution of any one participant leaves a positive difference of at least 0.15 points. Changing sample composition cannot explain this particular step if the visit and eligibility definitions were applied as reported.

But repeated-visit correlations matter. With a common correlation of 0.50 among changes from baseline the illustrative 95% interval is −0.09 to +0.82. At 0.75 it is +0.04 to +0.70. The actual covariance is unavailable. The timing pattern was spotted after seeing the table, and the intervals have no multiplicity protection.

In both groups the week-72 and week-120 means sit above straight lines through their neighboring visits. The trial scheduled additional swallowing and bone-density testing at weeks 96 and 144. No order of testing, clinic burden or effect on ratings is established. The pattern is less consistent in the five-item muscle score and the quality-of-life questionnaire. Missing visits could reverse several of the other comparisons. The separate 11DB placebo group lost more points in its first 24 weeks than its second 24. A universal annual cycle has little support.

## Could missing participants explain a faster underlying course?

Even using only rounded scores and the 48-week maximum, the measured week-144 groups had to lose some further mean function after week 48. The minimum loss was tiny in the continuous group and at least 0.29 points after switching. When the first period is also restricted to later completers, both acceleration and deceleration remain possible in each group.

For scale, the later 11DB trial's placebo group lost 1.38 points over 48 weeks (42 people, nominal 95% CI about 0.71–2.05). Suppose the 98 participants in each earlier sequence had lost that amount twice during the extension. To reconcile this with observed totals, the people lacking a week-144 measurement would need the following **mean losses from original baseline**.

| Missing at week 144 among extension entrants | Required cumulative mean loss | Highest possible mean final score¹ |
|---|---:|---:|
| 8 continuous | 25.8–26.0 points | 16.4 / 48 |
| 6 switching | 31.3–31.4 points | 11.5 / 48 |

¹ Upper limits use baseline totals, rounding and the original minimum score. These are extreme hypothetical requirements. They assign numeric outcomes even where a score may be undefined, for example after death. They cannot justify a treatment benefit. The cohorts had different eligibility and treatment histories, and one later placebo mean is an uncertain benchmark. A half-point comparison requires far less extreme missing outcomes.

**What to do next.** Seek aggregate counts and paired mean changes with SDs over 48→72, 72→96, 96→120 and 120→144 weeks. Separate planned visits from treatment end and include assessment order, rater, time from last dose, missingness reasons and mobility status. Check whether midperiod peaks persist across schedules and independent cohorts. A new 24-week comparison based only on the first post-switch interval risks a misleading estimate.

**Current value 4/10, potential 6/10.** High confidence in the direction change within the observed switch sequence under standard definitions. Low confidence that the pattern repeats, reflects drug exposure or reflects visit burden. The findings do not establish efficacy or guide clinical treatment.
