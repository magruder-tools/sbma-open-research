# W09 | Audit history and discarded interpretations

AI-assisted, preliminary · 18 December 2026 UTC · [Return to the result](nesting.md)

**The subgroup estimates below were withdrawn.** The analysis branch failed a joint compatibility test. They document the path to the finding and should not be entered into evidence tables as treatment estimates.

## Why the idea initially looked plausible

**02:35:07 UTC, W09.** The primary materials and several totals were already known. I predicted that separating participants with at least 50% residue at baseline from those excluded only because of later readings would still force an observed difference favoring active treatment by more than five percentage points. This was an exploratory reanalysis. The question was whether the published summaries could identify a group defined entirely before treatment.

**02:35:49 UTC.** In each arm 19 more pairs are present in the inclusive analysis than in the filtered one. Subtracting the filtered sums of change from the full sums gives about −418.05 in the active arm and −1.97 in placebo. The baseline summaries suggested 15 people at or above 50% in each arm with measurements at both visits. This left four omissions in each arm starting below 50%, if the scores and participants matched exactly.

For the proposed recovery of the high-baseline group, subtract the changes of those four from each omitted total and divide by 15. Their combined baseline scores would follow by subtracting the retained baselines and any unpaired baselines from the group below 50%. If their follow-up values were all at least 50%, their combined follow-up would be at least 200. For the active arm at least one of them must account for the maximum increase of 70 because the filtered maximum was 25 and a participant starting at 50 or more could not gain 70. That improves the lower limit on their combined follow-up to about 220. For placebo, no change exceeded about 48.

**02:36–02:40 UTC, W09c–d.** The [K101 longitudinal table, 2.7.3.3-33, p. 63](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=22) gives both the fixed-week-48 mean and mean change. Assuming the same scores and nested visits, subtracting the implied baseline totals from those at treatment end would leave combined omitted baseline scores below 50 in each arm. Under those assumptions, the high group was observed at week 48. This does not establish membership.

Could an earlier high reading exclude someone even after later clearance? [K101, Table 2.7.3.3-31, p. 60](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=19) shows 20 differences in active counts at week 24 versus 19 at treatment end. A single blanket rule for every follow-up would be difficult to reconcile with this if every week-24 pair were among the end pairs. This reinforced the need to check consistency across tables.

**02:39–02:41 UTC, W09b.** The later trial had a much smaller high-baseline group. I initially expected even the direction of the observed contrast would remain unclear. Checking published maxima, dispersion and changes suggested directional agreement under assumed common scoring, but there are fewer than five evaluable high baselines and a missing high endpoint. One missing observation can materially change such a comparison. I did not use it as validation or report reconstructed small-cell results. See [G100, pp. 26–27](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_G100_1.pdf#page=26), [K101, p. 43](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=2), and [K106, pp. 61 and 66](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=25). The earlier trial is the subject of the consistency result.

## How the apparent effect grew and why it was rejected

**02:42–02:43 UTC, W09e–f.** Under the per-visit exclusion assumption, the bound for the high group's treatment-minus-placebo mean change reached −22.10 points or lower. Subtracting this group from the published ≥20% stratum appeared to force a difference of at least **+5.57 points** among participants starting between 20% and 50%. This would have contradicted a simple graded effect of severity. If only one of the four active omissions below 50% crossed the threshold at the endpoint, the apparent reversal was no longer required.

The combination also appeared too large for a model in which untreated mean outcome f(X) increases by between zero and one point per additional baseline point and treatment adds a common shift. In that model g(X) = f(X) − X is nonincreasing and changes by at most one point per baseline point. Take independent draws A and P from the two arms' baseline distributions within each group. Then

−E[max(A−P,0)] ≤ E[g(A)−g(P)] ≤ E[max(P−A,0)].

Using E|A−P| ≤ √E[(A−P)²] gives an expected high-minus-middle difference of at least −18.79 points from the baseline distributions, while the supposed observed difference was at most −27.67. Sampling variation was still a serious alternative. A crude common-SD calibration from the two ≥20% groups gives an interaction standard error near 16 points. This was never an inferential test. Both the apparent reversal and this calibration depend on the failed assumptions.

**02:44:46 UTC, W09g.** Before the consistency calculation I expected a common set of scores would fit. At **02:45:29** a linear-programming check failed for placebo. I reviewed the original PDF cells again and tested the result without a scoring grid. At **02:48:07** the [counts and squared-change contradiction](nesting.md) showed why the subtraction could not be interpreted as planned. This result supersedes all proposed subgroup estimates above.

## What the unfiltered analyses alone can tell us

**02:48:38 UTC, W09h.** I dropped the filtered endpoint summaries. I expected that a linear prediction might still favor treatment but that a direct moment bound could include zero. That held under the following alternative assumptions. The baseline and paired treatment-end summaries still have to share X, and the 50% group has to be a subset of the 20% group.

Within the ≥20% stratum let n be its size and h the high subgroup size. Let z be the high-group indicator, x the baseline measurement and d the change. Center all three. Recover the least squares slope of d on x from the three displayed SDs,

b = (sᵧ² − sₓ² − sᴅ²)/(2sₓ²).

The linear prediction of the high-group mean is the overall mean change plus b times the difference δ between the high and overall baseline means, all within this stratum. The sum of squared residuals for change is (n−1)(sᴅ² − b²sₓ²). For z it is h(1−h/n) − (hδ)²/[(n−1)sₓ²]. Multiply the two residual sums of squares, take the square root and divide by h to bound the absolute error in the predicted mean by Cauchy–Schwarz. The calculation allows any remaining association between the two residuals.

The linear predictions are around −35.85 points for active and −17.70 for placebo. The residual bounds with rounded inputs are large enough to include a zero difference. A separate fractional check on a candidate two-reader grid, with and without threshold counts, also failed to force the direction. The grid is based on [Banno et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/), not a verified specification for this trial. Feasibility of fractional bin masses would not establish that a set of participants actually had these scores.

**Research value.** The withdrawn subgroup exercise, including the later-trial check, has current impact **1/10** as treatment evidence. The consistency test has current impact **6/10** as a decision about which subgroup reconstructions to trust. The next useful result would preserve both scores and participant membership across analysis versions. No source data were recovered.

[Arithmetic and alternate bound](nesting.py) · [Expected output](nesting-results.txt) · [Optional fractional check](nesting_check.py)
