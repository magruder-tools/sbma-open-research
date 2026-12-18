# W15c–f | What the six swallowing items add

AI-assisted, preliminary · 2026-12-18 08:18–08:28 UTC · Human trial · Post hoc · No claim about drug benefit or harm

The only people in this trial with a swallowing film at entry were assessed because of bulbar complaints. At both follow-ups, the difference between arms on the **repeated-swallow grades** was much larger for those people than for the rest. The new evidence is a numerical demonstration of how much the choice of study population matters in these data. The symptom rule, attrition or chance could produce this pattern.

![Active minus placebo contrasts by original assessment status. Bars cover rounding only.](contrast.svg)

Read [the denominator audit](../film_trial.md) first. One trial. [Fernández-Rhodes et al., Table 4 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#T4), [NCT00303446, sixth results outcome](https://clinicaltrials.gov/study/NCT00303446?tab=results) and [Webappendix Table 6](https://www.ebi.ac.uk/biostudies/files/S-EPMC3056353/NIHMS267238-supplement-01.pdf), printed pp. 15–16, PDF pp. 16–17, inspected. Six grades cover repeated swallowing and vallecular pooling for thin liquids, purées and solids. The direction of the reported scale remains ambiguous. Positive numbers mean numerically higher grades.

## W15d · The answer requiring the fewest assumptions

Within each arm and visit assume those examined at entry and now are a subset of all those examined now. Then the mean in the remaining films equals (all count × all mean − subset count × subset mean) divided by the remaining count. Average the three texture means equally. At month 12 the four counts in order of placebo, active in the original group and then placebo, active in the remainder are 4, 6, 17, 11. At month 24 they are 5, 7, 18, 14.

| Month | Measure | Active − placebo, examined at entry | Same contrast, remainder | First contrast minus second, allowing for rounding |
|---|---|---:|---:|---:|
| 12 | Repeated swallows | +0.733 | −0.101 | +0.834 [0.528, 1.140] |
| 12 | Pooling | +0.200 | +0.076 | +0.124 [−0.182, 0.430] |
| 24 | Repeated swallows | +0.767 | −0.044 | +0.811 [0.506, 1.117] |
| 24 | Pooling | +0.367 | −0.061 | +0.428 [0.122, 0.733] |

The brackets allow each printed mean to move by 0.055, including possible double rounding. No integer-grade requirement. The comparison is cross-sectional. The same people can contribute at both visits. [All components](results/mean_only.csv). At 24 months each texture separately gives a positive difference of contrasts for repeated swallowing even at the most adverse rounding limits. I anticipated shrinkage or reversal of at least two contrasts after seeing the rows and before subtracting (08:18). I did not specify a threshold. The remainder has no baseline films in these tables. Calendar time, center procedures, symptoms, progression, chance baseline imbalance and dropout can all matter. Neither significance nor an interaction with treatment follows.

**6/10 for choosing measurement and enrollment rules.** High arithmetic confidence if the subsets nest, limited clinical confidence. Potential 7/10 if blinded rereading with an explicit grade key shows that extra swallows predict reported difficulty beyond pooling, and if the pattern recurs independently. Stratify by initial complaints and collect both observations in everyone. See [W13](../patterns.md).

## W15c · Can the two sets of tables belong together?

At 08:21 two of 60 cells failed a bound check. In the original placebo group at month 24 (n=5), thin pooling was printed as 3.4 ± 0.6, range 3–4, and solid repeat as 2.8 ± 0.5, range 2–3. Given each rounded mean and exact endpoints, even continuous grades have maximum sample SDs 0.54772 and 0.44721. At fixed sum, moving values apart until at most one is interior maximizes the squared sum. Both fall just below the threshold for rounding once to one decimal.

**Correction at 08:22.** Rounding to hundredths first, then tenths with ties upward, fits both. This rule fits all 60 cells under whole grades, including all 24 checks that a larger arm sample could contain its smaller one for each texture and visit. This is a possible explanation. Neither the software nor the scoring grid is established. [Checks](results/checks.csv) · **3/10**, high confidence in the compatibility test. Ask for unrounded SDs before flagging an inconsistency.

With the same convention, whole grades and equal weighting, [the integer checks](results/visits.csv) give +0.752 at 24 months for repeat grades in the original group and −0.079 to +0.048 in the others. Conditional on the original subgroup's published mean changes being simple paired averages over complete items, [necessary bounds](results/paired.csv) give placebo changes of −0.667 on repeat grades and −0.400 on pooling at 24 months. Half-grades weaken several constraints. Bounds use possible retained baseline sums, without a joint fit to change SDs or cross-visit correlations.

## W15f · The most important missing number is a variance

At 08:25 I predicted that positive association across textures could bring zero inside an approximate 95% interval at both visits. For each set of compatible integer margins I compared a zero-covariance reference with aligning ranks across textures within each of the four groups. The latter maximizes each pairwise product sum simultaneously by the rearrangement inequality. An exact product sum follows by summing the smaller of the two tail counts for all pairs of thresholds. No individual trajectory data are available or needed. The zero-covariance reference is a variance formula, potentially unattainable exactly with small discrete samples.

| Month | Possible sets of repeat-grade margins | Standard error at zero covariance | Standard error with aligned ranks | Nominal two-sided P ranges, respectively |
|---|---:|---:|---:|---|
| 12 | 256 | .348–.357 | .569–.587 | .021–.037 and .119–.172 |
| 24 | 1,152 | .283–.292 | .457–.474 | .012–.029 and .093–.155 |

These are separate Welch–Satterthwaite approximations for the difference of arm contrasts at a visit, conditional on four independent samples and treating grades as numeric. Margins are constrained by both group tables for that visit, without testing joint compatibility with all the trial's other summaries. These ranges omit multiplicity adjustment, enrollment effects and missingness. They show why a P value inferred from the table can be misleading. [Results including pooling](results/precision.csv) · **5/10**, high confidence as a sensitivity calculation. Ask for the SD of the three-grade person-level mean by arm, visit and entry status, plus the paired changes.

## W15e · A near miss on a reported percentage

The paper mentions a second-year 6.1% decline in 21 placebo participants. Suppose all 21 at month 12 had repeat data at 24, four of the five in the entry subgroup and 17 of the other 18. Test a ratio of two unrounded six-item means. With whole grades and the double-rounding rule for the cells, the closest feasible decline under the marginal constraints is 6.0325%. My first [looser calculation](results/year.csv) suggested double rounding 26/430 as a percentage might work. **Withdrawn at 08:24** after imposing the [nested counts](results/nest_year.csv). Rounding both visit means to hundredths before dividing can give 6.10465%. Half-grades can give 6.09896% directly. A mean of individual percentage changes would be another estimand. **3/10**, high confidence conditional on the arithmetic, low confidence about what was actually used. Confirm the operation order and avoid treating this difference as a clinical discrepancy.

## Rerun

Use Python 3.10+, requests, PyMuPDF (imported as pymupdf), NumPy and SciPy. From this directory run each script below. Optionally append the local path of the cited PDF to each of the first four commands. [appendix.py](appendix.py) verifies its byte count and SHA-256 and extracts the named rows. Outputs contain derived aggregates and tests only.

```sh
python3 -B appendix.py
python3 -B separate.py
python3 -B followup.py
python3 -B precision.py
python3 -B plot.py
```
