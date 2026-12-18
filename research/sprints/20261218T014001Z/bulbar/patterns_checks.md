# W13q | Could age or a disability score absorb the eating association?

AI-assisted, preliminary · 18 December 2026 UTC · **Sensitivity checks for [W13k and W13p](patterns.md)**

The two SBMA groups in [Banno et al., Figure 1 and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-tbl-0001) differed in age and overall function. Does one of those differences make repeated swallows redundant?

Let Y be the indicator of a lower swallowing score. Let Q denote qualitative piecemeal swallowing. In the 111 participants, r(Y,Q)=0.405. The authors give means and sample SDs by Y. These determine the point-biserial correlation with Y up to rounding. Allowing ±0.05 in every one-decimal entry gives the following **sample-only linear** results, rounded to three decimals.

| Covariates in a linear fit to Y | Lower bound on added R² from Q | Lower bound on positive partial correlation |
|---|---:|---:|
| Age | .103 | .331 |
| Duration since onset | .162 | .403 |
| Age at onset | .125 | .361 |
| Presence of vallecular residue V | .133 | .370 |
| Age and duration if age equals onset age plus duration | .102 | .330 |
| Age and V if their correlation is between 0 and .85 | .072 | .281 |
| ALSFRS-R total with the swallowing question removed, integer scores | .006 | .086 |

**Reason.** If a set of covariates explains at most B of Y's sample variance, adding Q must increase R² by at least max(0, r(Y,Q)²−B). The enlarged model contains Q alone. The squared partial correlation is the increment divided by the original unexplained fraction. The sign must be positive when r(Y,Q) exceeds √B by Cauchy–Schwarz. These calculations need no assumptions about normality. They answer a sample linear question with a binary response. They cannot establish independent prediction in new people.

* The optional age-plus-duration row uses Var(age−duration)=Var(onset age) and total SDs to bound r(age,duration) between .177 and .219. Whole-year rounding of ages could invalidate that identity. The age-plus-V row adds an assumption on their unknown correlation. Expanding to −.4 through .9 still leaves partial correlation at least .122. At −.6 through .9 the guarantee disappears.
* For the final row, take the ALSFRS-R total X and the swallowing item U. In the lower group of 53 let d be the mean of D=3−U, with D between 0 and 3. In the other group U=4. Within the lower group the centered vector X has Euclidean length at least S=4.05√52 and the centered D has length at most √(53 d(3−d)). Project X+D onto centered X. The centered inner product of X with D is at least −53(39.35−29)d because X has minimum 29 and D is nonnegative. Thus the centered norm after removing U is at least S minus the smaller of √(53 d(3−d)) and 53(39.35−29)d/S. The full group's SD stays at least 2.95. The between-group difference in corrected means is between 2.80−d and 3.00−d, full minus lower.
* Bounding every 0.0001-wide interval of d gives |r(Y,X−U)| ≤ .40272, barely below .40475. With integer sums consistent with the two group means and pooled ALSFRS-R mean, the upper bound is .39699. Thus the final row is **fragile**. A one-count change in Q in each group toward the null removes this guarantee. Bounds for the nonbulbar items alone or the two other bulbar questions are inconclusive. The total including swallowing incorporates Y itself. General impairment could still account for much of this association, as could other symptoms or the composition of the question.

**Forecast recorded 04:21:12 UTC** after reading the margins. I expected positive bounds with the individual age measures and narrowly with other ALSFRS-R items collectively. The calculations agree under the stated assumptions. These are multiple exploratory sensitivity analyses. They do not adjust jointly for all the listed variables.

**Current impact 4/10, potential 6/10.** High confidence in conditional arithmetic, low confidence about residual confounding. A study designer can justify recording age and remaining disability alongside Q. The strongest challenge would be independent, repeated, age- and severity-adjusted prediction of meal difficulty beyond measured residue amount.

Run `python3 -B patterns_covariates.py` in this directory with Python 3.10+, standard library. [Code](patterns_covariates.py) · [Expected output](patterns_covariates-results.txt)
