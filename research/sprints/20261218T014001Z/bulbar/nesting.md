# W09 | A swallowing subgroup that disappeared under verification

AI-assisted, preliminary · Human evidence · 18 December 2026 UTC · **Conditional inconsistency, subgroup claim withdrawn**

**Do not infer which patients responded by subtracting the two JASMITT-06DB swallowing analyses.** It is tempting to interpret the extra 19 observations per arm as people whose original scores were simply left out. Combining the Japanese placebo summaries under that assumption gives two incompatible requirements. **At most three** people starting below 20% could have been left out by the counts. **At least four** must have been left out by the changes.

This matters for a proposed trial-design decision. Do not select patients for a treatment study using a high first-swallow residue cutoff on the strength of this subtraction. The calculation does not question the diagnosis, assert an error by a particular investigator, or determine whether leuprorelin helps swallowing. A different reading, score version, grouping variable or analysis population could explain the mismatch.

## What was checked

In the Japanese trial, researchers scored the percentage of barium remaining in the pharynx after the initial swallow. Call the baseline percentage X, the percentage at treatment end Y and the change D = Y − X. Lower is better on this imaging measure. The filtered analysis excluded high readings and the full analysis included them. Treatment end means 48 weeks or discontinuation.

The [regulatory review, A100, p. 6, Table 1 and footnote 3](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=8) describes the scoring rules. [Study report K105, p. 7](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=31) distinguishes the analyses and describes changes after unblinding. The [clinical efficacy summary, K101, p. 43](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=2) already discusses larger treatment differences at higher baseline scores. [Earlier project work](https://github.com/magruder-tools/sbma-open-research/tree/main/research/clinical-evidence) questioned duration as a selector. These observations motivated a closer look at severity.

I checked the Japanese PDF pages directly, including the maxima, headings and denominators. The figures below are from the **placebo** group. Several files summarize the same trial. They do not provide independent replication.

| Source and table | What the check uses |
|---|---|
| [K107, 2.7.6.3-4, printed p. 111](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=20) | 06DB baseline n = 97, mean X = 18.56. The baseline summary excluding ≥50% has n = 82 and maximum X = 45.0. |
| [K105, 2.7.6.1-8, p. 16](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=40) | Full pairs n = 96, mean X = 18.65, maximum D = 48.0. |
| [K105, 2.7.6.1-6, p. 15](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=39) | Filtered pairs n = 77, maximum X = 35.0, mean D = 0.25, SD = 7.161. |
| [K101, 2.7.3.3-17, p. 43](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=2) | X below 5%, n = 33, mean D = 3.06, SD = 8.456. X from 5 to below 20%, n = 38, mean D = 6.03, SD = 13.278. |

The sources for K107's baseline summary and K101's subgroup summary include different study reports. K107 is the extension file. It explicitly shows baseline at the start of the double-blind study. [K105, Table 2.7.6.1-4, p. 13](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=37) repeats the same filtered baseline values. [K100, Table 2.7.3.3-9, p. 35](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=54) repeats the full baseline values.

### The assumption being tested

Suppose the smaller groups are subsets of the larger ones, the same scores apply wherever a person is represented, the baseline labels refer to that X, and the summaries are ordinary unweighted measurements. Allow rounding to the displayed decimals.

**First, the counts.** The total X missing from the drop from 97 to 96 is close to 97 × 18.56 − 96 × 18.65 = 9.92. Even under rounding it is below 11. Thus the 96 pairs would still include the 15 high baselines and at least one further baseline near 45. None of these 16 could be among the 77 filtered pairs, whose maximum X is 35. Of 19 removed, at most **three** can have X below 20. This argument needs no choice between excluding at one follow-up or several.

**Next, the changes.** Let S be a sum of D and Q a sum of D². From n, mean m and sample SD s, these are nm and (n−1)s² + nm². Rounding outward gives these constraints.

| Group | S | Q |
|---|---:|---:|
| 71 people starting below 20%, both K101 rows combined | ≥329.765 | ≥10,498.07 |
| All 77 filtered pairs | ≤19.635 | ≤3,902.83 |

If at most three of the 71 were removed, their individual changes are between −20 and +48.05 because Y cannot be negative and the reported maximum change is 48.0. The remaining low starters must contribute at least 329.765 − 3 × 48.05 = 185.615 to the filtered S. That leaves at most nine other filtered pairs to contribute a sum at or below 19.635 − 185.615 = −165.98.

By Cauchy–Schwarz, those other pairs need at least 165.98²/9 in squared changes. Consequently the original 71 low starters could have at most

**3,902.83 − 165.98²/9 + 3 × 48.05² ≈ 7,768.2**

in squared changes. They require at least **10,498.07**. Fewer than three omissions would make the discrepancy larger.

### Stress tests and limits

* Subtracting the ≥20% row from the full paired summaries instead gives a required minimum of 10,493.41 and an upper bound of 7,789.92. Treating the printed SDs as population SDs also leaves a wide contradiction. The full and three baseline-group summaries by themselves passed a rounding check of the first two moments in both arms.
* An optional fractional optimization over a candidate rating grid likewise found the combined placebo constraints infeasible. The active constraints passed this weaker feasibility check. The arithmetic above requires no grid or optimization.
* Changing only D while holding the memberships and X labels fixed would require at least 0.92 percentage points of root mean square discrepancy among the retained low starters. This is a necessary lower bound, calculated with the Euclidean triangle inequality in the script. Reclassification could change the argument entirely. It takes just one extra low omission to evade this particular test. That does not establish a particular explanation.
* Removing the filtered endpoint summaries gives an alternative check. Given common baseline coding, the full data allow a conservative range of **−41.11 to +4.81** percentage points for the raw treatment contrast in the high-baseline group using a covariance bound. It crosses zero. This is an outer range, not a confidence interval or proof that every value is possible.

## Decision and next check

**02:48:07 UTC, W09g. Current impact 5/10.** The initial analyst favored 6/10. The narrower score reflects the fact that this rules out a specific secondary interpretation, leaving the randomized primary comparison intact. Confidence is high in the incompatibility conditional on the definitions and low in any explanation for it. A difference of weighted totals can still be computed. It cannot by itself identify the changes of a particular group. This does not invalidate comparisons based only on the unfiltered analyses.

**Potential 7/10** if the source analysis can distinguish rater changes from patient selection and support an independently reproducible relation between baseline severity, randomized treatment and meaningful swallowing function. The weak link is the assumption that the same numeric scores carry through the analyses.

The most useful check would be an aggregate cross-tabulation in each arm of baseline group (below 5, 5 to below 20, 20 to below 50, at least 50) by inclusion in each scoring analysis. For each cell give the case count and sums and squared sums of changes under both readings, respecting disclosure limits. Specify the readers, the score used to assign groups and whether a different visit could trigger exclusion. Keep all follow-up scores in a preplanned analysis of baseline severity. Check fixed week 48 and link to eating difficulty separately. There is no treatment recommendation here.

[Chronology, withdrawn calculations and alternative check](nesting-audit.md) · [Code](nesting.py) · [Expected output](nesting-results.txt) · [Optional check](nesting_check.py) · [Optional output](nesting_check-results.txt)

Run `python3 -B nesting.py` using Python 3.10+ with no packages. The optional `python3 -B nesting_check.py` also needs NumPy and SciPy. These scripts use public summary values only.
