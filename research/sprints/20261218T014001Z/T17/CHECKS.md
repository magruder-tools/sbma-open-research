# T17 · Can the timing pattern be explained away?

[Summary](README.md) · [Methods and sources](METHODS.md)

## Treatment-emergent symptoms

The sponsor safety summary [K102, pp. 13–15](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K102_1.pdf#page=9) defines two pooled analyses. The active column of 区分 1 includes 100 initially active 06DB participants, 98 people who switched from placebo and 42 initially active 11DB participants. It starts the onset clock on the first day of active dosing, even in those who switched. New events between 06DB end and the first 07OP dose in the switch group were excluded from this pool. The active column of 区分 2 includes only the 100 and 42 initially active participants, through blinded follow-up. Its placebo group contains 99 and 42.

For early intervals shared by the two active pools, subtract people with a coded event in the smaller pool from the corresponding count in the larger pool. This requires the same coding, exposure-clock definitions, reporting and observation rules in the overlapping trial groups. The major source is [K103, Appendices 9 and 11](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K103_1.pdf#page=47), both using MedDRA/J 19.0. The onset-day footnote for the blinded table identifies two omitted events of other types. I used days 0–83, 84–167 and 168–251. Later intervals have different widths or mix periods and cannot be subtracted in this fashion.

| People with events starting on days 0–83 | Blinded active /142 | Blinded placebo /141 | All active /240 | Derived newly switched /98 |
|---|---:|---:|---:|---:|
| Decreased libido | 8 | 0 | 14 | 6 |
| Hot flush | 8 | 1 | 12 | 4 |
| Nasopharyngitis | 22 | 21 | 29 | 7 |
| Any adverse event | 81 | 66 | 128 | 47 |

* [Interval estimates](onset_inference.csv) give a 95% Wilson interval of 2.8%–12.7% for 6/98. All 14 coded decreased-libido reports in the active pool have onset within the first 84 days. The cumulative 06DB/07OP table independently shows 4 original active and 6 switch participants, compared with 4 and 0 in 06DB alone. The additional four active 11DB participants complete the arithmetic. This is cross-checking the same records. Onset is not duration, resolution or the number affected by unreported symptoms.
* The [blinded risk differences](blinded_events.csv) are exploratory. I use Newcombe differences of Wilson intervals and two-sided Fisher tests, without multiplicity correction. The first-84-day blinded excess was 5.6 percentage points for decreased libido and 4.9 for hot flush. Nasopharyngitis differed by 0.6. Any event differed by 10.2 points initially but only 1.5 over the full blinded interval.
* The forecast of excess hot flushes in the delayed group compared with continuous treatment did not receive support. [Cumulative checks](cumulative_checks.csv) give 23 people with hot flush in A over 06DB/07OP versus 10 in 06DB alone. At least 13 more are counted later. The P totals were 10 and 2, permitting 8–10 after 06DB. Subtracting the 23 continuous and 6 other active 11DB cases from 38 in the full active pool gives 9 for the switched active period if preferred terms are conserved. Separate trial tables can use earlier dictionary versions. The cumulative comparison mixes gap and exposure time, recurrent reports and prior susceptibility. It cannot identify continuing-group events in the **same first 24 weeks** of the extension.
* No comparable fall counts in the relevant early windows were available in the reviewed timing tables. The 2% inclusion threshold and preferred-term coding make an absent row uninterpretable. I did not replace falls with bruises. Nasopharyngitis is a rough comparison, with no expectation that exposure and ascertainment would match the symptoms of interest.

The counts cannot establish whether anybody with a particular symptom had any particular questionnaire result. Open treatment, guesses about earlier assignment or changing expectations can influence reporting. The observed switch gap also partly reflects a lower score in the continuing group, which a direct effect confined to newly exposed patients would leave unexplained.

## How much of the initial difference could a few extreme scores carry?

These checks remove **any** group up to a specified size. They do not identify those reporting symptoms. Their purpose is to challenge the extreme proposition that after removing all reporters of one coded event, no mean gap could remain. They are not mediation estimates. Deleting people after randomization creates selection bias.

For the initial week-24 06DB comparison the compatible change totals are +77 in 100 active and −9 in 99 placebo. Four active participants and no placebo recipients had a decreased-libido report over the full blinded period. Even if the four largest active rises were each the observed maximum of 10, the remaining mean would be at least 37/96. The gap over placebo remains at least 37/96 + 9/99 = 0.476.

The hot-flush test is numerically fragile. Ten people in A and two in P have reports in the full 06DB interval. Across both blinded placebo groups, only one person is listed with onset before day 252. Under compatible coding and timing, this permits at most one early P reporter through week 24. A maximally conservative deletion uses all ten A reports, even though some may be later. This leaves a mean gap of at least 0.022 using the compatible sums and weak rank inequalities. Allow two P reports or a combined group of 14 A reporters, and the exercise becomes inconclusive.

[limits.py](limits.py) checks this calculation two ways.

1. **Without p-value reconstruction**, vary the A sum S over 75–85 and P sum U over −14 to −5, keeping the printed mean difference 0.9 within rounding. Let T be the sum of the largest ten A changes. The largest is 10. The other nine contribute at least (T−10)²/9 to the sum of squares. Of the remaining 90, at least 15 are at least 3, and a further 25 at least 1, by the reported upper quartile and median. One of the bottom 50 is −7. The other 49 then sum to at most S−T−63. A necessary inequality is

       100 + (T−10)²/9 + 135 + 25 + 49 + min(S−T−63,0)²/49
       ≤ 99 × 2.855² + S²/100.

   Evaluate (S−T)/90 − (U+9)/98 over integer totals. The [least lower bound obtained](without_p.csv) is just +0.0027. Very small changes in assumptions can therefore erase this result.

2. [Integer frequency optimization](deletions.csv) uses separate frequencies for deleted and retained groups, the rounded t-compatible moments, extrema, and rank inequalities. With n=100, the optional stricter version makes the quartiles and median averages of their two middle ranks. At n=99 it uses the empirical ranks. It never reconstructs participant identities or actual cross-measure associations. These restricted summaries need not capture all constraints. A range crossing zero does not prove a reversal occurred or is feasible under every unreported margin.

[Other settings](other_deletions.csv) allow much less certainty. Up to four excluded P changes can leave a small guaranteed switch gap, but a weak range bound fails for six. The 11DB contrast also loses such a guarantee for four. These checks support no broad assertion that symptoms did or did not cause the observed differences.

## Function and quality of life can move in different directions

At [week 144](week144.csv), the modified QMG change favored the continuously treated sequence, A minus P about −0.84 points. ALSAQ-5 change favored delayed treatment, +0.89. ALSFRS-R differed by roughly −0.08. The first comparison included 90 and 91 completers, the others 90 and 92. These are different measures and partially different samples. After 96 weeks on drug in both sequences, they cannot identify a long-term treatment effect against placebo.

To test the directional difference on comparable numerical scales, divide the QOL and QMG contrasts by their respective pooled 06DB week-48 change SDs, 2.855 and 1.840, and subtract. Treat the units provisionally as fixed. The [raw difference](discordance.csv) is 0.768. With unknown cross-outcome covariance, the sum of the two standard errors is a conservative bound, giving a nominal interval of about 0.095 to 1.441. After baseline adjustment the difference is 0.639, with a lower endpoint near 0.007 using those same units. These are related, selected analyses.

The [rounding check](baseline_precision.csv) varies the baseline means within the score and change constraints. The [additional check](weighting.csv) also applies the raw week-144 group tests (QMG difference −0.6, p=.220 and QOL +0.2, p=.743). The lower endpoint is still close to zero with the planned scaling. Changing the units to baseline SDs or equal point weights moves it below zero. Variance from estimating the scale factors, multiple testing and attrition all remain. This result does not justify saying that treatment improves muscle performance at the cost of quality of life.

The [independent trial check](blind.csv) also weakens a mechanistic claim. At 48 weeks, raw QMG change favored original active treatment in 06DB, but favored placebo in 11DB. In 11DB the active group had started with a better score. Starting imbalance and regression to the mean deserve attention before emphasizing a difference between instruments.

## Forecast and analysis chronology

UTC, 18 December 2026. Internal forecasts made during exploration, not prospectively registered tests.

| Time | Prediction and result |
|---|---|
| 03:36:50 | After seeing the reported means I expected two start-period QOL contrasts above half a point, a smaller contrast in 11DB, and attenuation of the week-144 standardized gap after baseline adjustment. These occurred. |
| 03:40:35 | Expected more hot flushes when treatment started in both phases, compared with placebo then continued drug. The second part did not gain support. |
| 03:42:07 | After inspecting cumulative totals, predicted fewer than ten switch-period hot flush reports and no clear excess over continued dosing. The aligned early intervals fit this. |
| 03:43:38 | Predicted that the early mean gap would survive deleting four or ten active reports but might lose a guaranteed sign after deleting two placebo reports too. The bounds agree. The later check restricting P to early onset was post hoc. |
| 03:52:02 | Predicted the same-person week-24 versus week-72 contrast would exceed its 48 versus 96 counterpart and the corresponding standardized muscle and function comparisons. The central estimates agreed, with overlapping identification ranges. |
| 03:55:20 | Predicted a positive switch-window excess over the immediately preceding period among those measured three times, less secure when requiring four visits. The bounds support that sample statement, with considerable statistical uncertainty. |

All strength judgments are conditional on the published definitions. The code and summary tables contain public aggregates only.
