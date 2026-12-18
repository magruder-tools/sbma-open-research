# W13–d | One promising association comes from a poorly repeatable count

AI-assisted, preliminary · 18 December 2026 UTC · **Exploratory, n=20**

[Banno et al., ad hoc study and supplementary Tables S4–S7](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-sup-0001) studied 20 men with SBMA on two occasions 7–30 days apart. Three 3 mL barium administrations and one 10 mL administration included intervening clearing swallows. I read the paper and supplementary tables. Overlap with the [main 111 participants](eating.md) is possible.

For the larger administration, **the count of swallows retained a positive rank association with reported oral symptoms even after accounting jointly for initial throat residue and reported pharyngeal symptoms**. The sample partial correlation must be at least .286 under the printed values and assumptions below. The analogous bound using final residue is .269. The two adjustments use one residue measure at a time.

**Why keep this exploratory?** The 10 mL count had an intraclass correlation of just .361 (95% CI −.076 to .685), against .882 for initial residue and .655 for final residue. The mean count for three smaller administrations had an ICC of .731, but the same rank guarantee for oral symptoms did not follow. This contrast suggests testing the repeatability of what people do to clear the mouthful alongside the amount left. It cannot decide which volume to use or whether a higher count signifies successful compensation.

## What the table permits

S7 gives three groups of Spearman correlations, each with eight clinical measures under three administration summaries. That makes 72 comparisons. The smallest printed P was .010. None meets a simple Bonferroni cutoff for 72 tests. A conventional two-sided t approximation with n=20 agrees with every printed P within .002. The calculations require ranks computed on the same people, consistent tie handling, and no differential missingness. The agreement of P values supports the denominators without proving the pairing.

Let C be count, F initial pharyngeal residue, S residue after the sequence, O the SDQ-J oral score and P its pharyngeal score. These letters represent centered, unit-length rank vectors. At 10 mL the published correlations of C with O and P were .421 and .320, of F with O and P .297 and .388, and of S with O and P .136 and .093.

1. For any proposed x=corr(C,F), removing F gives t=corr(C,O | F)=(.421−.297x)/√[(1−x²)(1−.297²)] and u=corr(C,P | F) analogously using .320 and .388.
2. Whenever t is greater than |u|, removing P as well leaves a positive partial correlation of at least √[(t²−u²)/(1−u²)]. This follows by comparing explained variance of the residual count using one and then two other residuals. It needs no knowledge of corr(O,P).
3. The code covers the entire x range with narrow intervals, discards impossible intervals by Cauchy–Schwarz and allows ±.0005 in all four printed coefficients. The lower bound of .286 survives this rounding. With ±.005 this particular guarantee disappears. Perturbation is a stress test. Statistical uncertainty in 20 people could be much larger.

The reverse claim is weaker. F and P need not keep a positive association after C and O are removed. A positive definite matrix matching these four correlations but with corr(C,F)=−.70 and corr(O,P)=.99 yields a negative partial. This is a mathematical counterexample for these four inputs alone. If corr(C,F) is constrained to 0–.85 the partial is at least .192. S4 SDs imply an ordinary oral–pharyngeal correlation near .745 if the score adds exactly, but they do not supply the rank correlation. The subscale names are imperfect anatomical labels. A [Greek multiple sclerosis study, Methods and Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC13763491/) found that a repeated-swallowing item loaded on both empirical components. Transfer to Japanese SBMA cannot be assumed.

## Other tests and a failed prediction

* At 10 mL, count vs SWAL-QOL symptoms was −.426 and vs ALSFRS-R bulbar −.461. Removing F alone leaves absolute partial correlations at least .308 and .399, respectively. Removing S alone leaves .408 and .446. These are separate tests.
* Removing **both** F and S leaves at least one of those two absolute partial correlations above .118. Restricting corr(F,S) to 0–.70 raises the guarantee to .281. This bound does not identify which outcome survives. The code tests signed mixtures of the two clinical rank vectors with absolute weights summing to one. If a mixture has correlations f and s with F and S, its projection onto them has squared length (f+s)²/[2(1+k)] + (f−s)²/[2(1−k)], with k=corr(F,S). Subtract that from its squared correlation with C. Any positive remainder lower-bounds the squared projection on the normalized residual of C. Dividing its square root by an upper bound on the weighted sum of the outcomes' residual lengths bounds the larger absolute partial correlation. Endpoint bounds over intervals in k cover rounding.
* Across all eight clinical measures, I minimized the largest discrepancy between the count-correlation column and any linear combination of the two residue columns. The optimum was .113 for 10 mL, **below** .115 for the first small administration and above .070 for the three-small mean. The code checks normalized linear contrasts on every triple of rows. With two predictors a dual optimum needs at most three rows. This descriptive metric does not measure predictive validity.

**Chronology and decision.** December 18 UTC. At 03:47:07 I had read S7 and expected 10 mL to lead the first small administration. That failed. At 03:48:14 I expected the two-residue bounds to exceed .10 unrestricted and .25 with the stated restriction. At 03:56:11 I predicted a positive oral association beyond F and P. Both checks worked. At 03:57:39 I sought rank constraints that could settle the reverse association. The available score moments proved insufficient for my analysis.

**Impact 3/10, potential 6/10.** High confidence in the conditional algebra, low in a reproducible clinical signal. Before selecting a count as an endpoint, repeat its measurement on separate days and compare changes in actual meal effort, including sensitivity to questions that themselves mention repeated swallowing. An independent, reproducible contribution beyond both residue measures would raise its value.

Run `python3 -B count.py` with Python 3.10+ standard library. It reads the [public supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC5553229.1/ACN3-4-534-s001.docx) in memory or accepts the saved file path as its first argument and verifies the source digest.

[Code](count.py) · [Expected output](count-results.txt)
