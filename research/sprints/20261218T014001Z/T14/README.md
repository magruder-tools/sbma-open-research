# T14 · Can the two old first-swallow analyses be compared by subtraction?

**The printed 06DB placebo summaries cannot all describe unchanged scores under simple exclusion.** A direct test using the reported variances fails by a factor of about nine. This rules out one way of recovering a subgroup from the public data. It does not tell us which readings, visit definitions or analysis files changed. It leaves the published comparisons intact as separately reported analyses.

The difference matters if a proposed reanalysis assigns the change in the apparent treatment contrast to participants with high baseline residue. The old restricted analysis compared 79 treated and 77 placebo pairs. The inclusive analysis compared 98 and 96. Neither excluded set can simply be called the baseline-high subgroup. The regulator also specified a restriction on postdose values. An outcome-based selection can itself change a contrast.

**Preliminary assessment, 03:02 UTC.** Current impact 5/10. This second calculation strengthens the case against using the subtraction for trial enrichment. Confidence is high under common-score assumptions and low about which definition needs attention. [W09](../bulbar/nesting.md) records the earlier forecast and withdrawal. Potential 7/10 only if an independent trial also shows a clinically meaningful interaction under a verified measurement rule.

## What the documents say

[The PMDA review](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=8), printed pp. 6–7, Tables 1(a), 3(a) and note 3, distinguishes three analyses. Both old methods score residue after the first swallow. One includes high values. The other requires residue below 50% both at baseline and at the relevant postdose assessment. Treatment end can be week 48 or discontinuation. The new method measures a sequence of swallows. It cannot be interpreted as another filter of the old first-swallow scores. The old inclusive analysis was added after unblinding. The [trial summary](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=31), printed pp. 7–8 and 14, describes this history. Its p. 7 prose uses “exceeds 50%” once while its label, p. 8 and the review use the inclusive boundary. No argument below relies on equality at exactly 50%.

## A contradiction from aggregate data

Let X be baseline residue, Y treatment-end residue and d = Y − X in percentage points. All scores X and Y are nonnegative. Suppose the old restricted baseline contains all baseline readings below 50 and its paired observations form a subset of the old inclusive pairs with **the same participant scores**. Suppose each set of inclusive baseline strata partitions those same inclusive pairs. Test those assumptions jointly.

| Placebo group in 06DB | n | X mean (SD) | d mean (SD) |
|---|---:|---:|---:|
| Inclusive baseline | 97 | 18.56 (26.516) | — |
| Inclusive pairs | 96 | 18.65 (26.641) | 0.18 (18.152) |
| Restricted baseline | 82 | 8.18 (9.052) | — |
| Restricted pairs R | 77 | 7.77 (8.283) | 0.25 (7.161) |
| First inclusive stratum | 33 | 2.06 (1.059) | 3.06 (8.456) |
| Second inclusive stratum | 38 | 7.83 (3.030) | 6.03 (13.278) |
| Third inclusive stratum | 25 | 57.00 (26.418) | −12.50 (26.536) |

Calculations allow ±0.005 in means, ±0.0005 in SDs and ±0.05 in the reported maximum change of +48.0. For any group with size n, mean m and sample SD s, the sum is nm and the sum of squares is (n−1)s² + nm².

1. Call the first two strata together L, with 71 pairs. Their labels place X below 20. Even if grouping used another reading, all reported X values within these two groups must be below 27. A sample maximum is at most m + (n−1)s/√n. Both rows meet the looser bound after rounding.
2. Five restricted baseline readings are absent from R. Subtracting the baseline moments of R from the restricted baseline gives a sum at most 73.265 and a sum of squares at least 2,246.87. If every one were at most 27, that sum of squares could be at most 27 × 73.265 = 1,978.155. Thus at least one exceeds 27. The printed X maxima 45 vs 35 also demonstrate a loss at the upper end.
3. There is one unpaired inclusive baseline reading. Subtraction of the two inclusive baseline sums puts it below 11. Under nesting, this accounts for a different one of the five absences. Therefore **at most three pairs from L can be missing from R**.
4. The sum of d over R minus its sum over L is at most −310.13. The corresponding difference of sums of squares is at most −6,595.2479. To obtain the group in R outside L, add back the at most three L pairs missing from R. Each has |d| ≤ 48.05, since Y ≥ 0 and X < 27 and the inclusive maximum increase is +48.0.
5. The remaining group in R outside L has at most 77 − 71 + 3 = 9 pairs. Its d sum is at most −165.98. Its sum of squares is at most −6,595.2479 + 3 × 48.05², or **331.17** after outward rounding. Yet the Cauchy inequality requires at least 165.98² / 9, or **3,061.04**. No such group exists.

## Stress tests and scope

- All six first and second moment intervals across X, Y and d for the three strata overlap the inclusive summaries separately, in both arms. Subtracting just the restricted from inclusive pairs yields superficially plausible covariance matrices for 19 pairs, with implied X–Y correlations −0.059 and −0.144. These simpler checks fail to reveal the incompatibility.
- Using population SDs throughout still fails. The analogous active-arm bound alone permits one omitted low-stratum pair. That does not establish exact active-arm nesting.
- Four omissions would escape this particular inequality. With three, even the most favorable change cap would need to be at least 54.67, far above 48.05. These are diagnostics, not proposed corrections.
- A change in the actual readings retained, different eligibility for the baseline display, different cohorts, or a visit or table discrepancy could break the assumptions. Grouping by another baseline variable alone does not suffice if reported X and d stay unchanged. No specific explanation is proven.
- The most useful adjudication would be an aggregate cross-tab of baseline stratum, endpoint eligibility, measurement version and visit source with counts and sums of X, Y, d and their squares in each cell. No participant records are needed.

## Reproduction and sources

Run `python3 check_moments.py` using Python 3.10 or later. The decisive inequalities use rational arithmetic. [Results](results.txt) and [PDF digests](source_sha256.txt) accompany the script. All document pages below use printed numbering. Figures and tables repeating the same trial do not supply independent participants.

| Document | Locator |
|---|---|
| [K100](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=54) | p. 35 Table 2.7.3.3-9, 06DB single first swallow baseline from the meta-analysis report. Also pp. 30, 39–40 Tables 2.7.3.3-4, -12 and -14. |
| [K105](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=37) | p. 13 Table 2.7.6.1-4 restricted baseline. pp. 15–16 Tables 2.7.6.1-6 and -8 old restricted and inclusive paired scores and extrema. Table -7 uses the new method. |
| [K101](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=2) | p. 43 Table 2.7.3.3-17, 06DB columns, old inclusive strata. p. 60 Table 2.7.3.3-31 shows varying visit-specific counts. |
| [K107](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=20) | p. 111 Table 2.7.6.3-4 includes the original full baseline set. Use the old row including 100%, separate from the row excluding 100%. |
| [G100](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_G100_1.pdf#page=29) | p. 29 Fig. 2.5.4-2 counts sum to 195 vs 165 baseline readings by bulbar score. p. 35 Table 2.5.4-9 repeats the strata. |

**Audit chronology, 18 December 2026 UTC.** At 02:49:18 the independent check expected the old paired analyses to permit nesting and the new scoring to differ. That first expectation failed. After inspecting the tables and considering the coordinator's suggested partition, the placebo contradiction was anticipated before the exact calculation at 02:55:14 and verified at 02:55:53. Independent comparison with the parallel analysis followed. The 27-point bound and stress tests are exploratory. This is an AI-assisted secondary consistency check. It cannot estimate an individual treatment effect.
