# W11 | Functions that track together at one visit can change quite differently

AI-assisted, preliminary · Human evidence · 18 December 2026 UTC · **Conditional result with a separate small-cohort check**

**Trial designers should ask for the correlations among changes before deciding that two measurements are redundant or using baseline correlations for power calculations.** In two Japanese studies, an average correlation across five areas of function was about 0.43 or 0.29 at baseline and close to 0.04 for changes over 48 weeks. A separate US workbook showed the same direction for a narrower question about walking.

This describes the measurements. Daily variation, coarse scores and errors that differ across tests could all produce this pattern even if a single disease process drives progression. Averages can also conceal positive and negative associations that cancel.

## What can be recovered from published tables?

If a score is a sum, its variance equals the sum of the component variances plus twice the sum of the pairwise covariances. Write s for the SD of the total and sᵢ for each component SD, in the units in which it enters the sum. Then

**r̄ = (s² − Σsᵢ²) / [(Σsᵢ)² − Σsᵢ²]**

is the average pairwise Pearson correlation weighted by sᵢsⱼ. For changes one can use the absolute mean change divided by the absolute standardized response mean (SRM) to recover the SD. The formula also works directly with standard errors (SEs) if every component and the total use a common divisor because it cancels. This is useful in view of the [SE uncertainty in W10](denominators.md).

| Study and sum | Baseline r̄ | 48-week change r̄ | Conservative change range from SEs |
|---|---:|---:|---:|
| 2015 Japanese SBMAFRS, 41 followed | 0.432 | about 0.044 | 0.027–0.079 |
| 2022 Japanese functional composite, 54 followed | 0.287 | 0.044 | 0.032–0.055 |

**Assumptions matter.** These are empirical summaries conditional on paired, common cases in each set of columns, equal weighting and consistent scoring. The ranges are outer rounding limits with the displayed scale factors held fixed. They do not cover sampling variation. Both papers have separate discrepancies between visit and change rows. We cannot certify the underlying denominators or scoring.

* [Hashizume et al. 2015, Tables 1, 2 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/#T5) sum bulbar, upper limb, trunk, lower limb and breathing scores. I used the author manuscript. W10's integer-moment limits imply r̄ of 0.037–0.052 for the changes. The table above uses midpoints of those SD bounds. Using only rounded means and SRMs allows −0.006 to 0.097. The baseline range is 0.382–0.486. The printed bulbar visit means cannot reconcile with the change.
* [Inagaki et al. 2022, Tables 1–2 and the equation in Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581920/#Tab2) sum standardized tongue pressure, grip, peak flow, walking speed and forced vital capacity (FVC). I used control SDs of 7.84, 6.4, 22.4, 2.0 and 11.8 as printed in the equation. Allowing those coefficients to vary by rounding and using either 11.8 or the alternative FVC value of 11.1 from Table 1 gives 0.255–0.303 at baseline and 0.025–0.057 for changes via SRM. The reported tongue means and visit SDs conflict with the changes. Even leaving the SD of tongue-pressure change completely free, the average change correlation can be **at most 0.179** if the other four and composite SDs stand. Setting its contribution to zero gives the largest positive upper bound.
* Both Nagoya observation windows include 2013–14. Participant overlap is unknown. In 2022, 43 of the 97 initial participants left for other studies. Multiple calculation paths on the same table are internal checks. The earlier [CO-17](https://github.com/magruder-tools/sbma-open-research/tree/main/research/functional-composite-audit) already documented a denominator issue and walking speed's high SRM.

## Can the change in weights alone explain the result?

In the 2015 scale study, **no**, given the component summaries. Suppose a hypothetical planner combines observed change SDs with the baseline correlation matrix. Every possible baseline correlation matrix compatible with the summary then gives an SD for change of **at least 3.05**, versus **at most 2.665** from the change row under W10. The resulting variance would be at least **31% higher**. Using only a common SE divisor still forces at least 12% excess variance. At fixed target effect, this would matter for a simple trial size calculation. It does not establish that an investigator made this substitution.

For a short proof, represent correlations as dot products of unit vectors uᵢ. Let xᵢ and dᵢ be baseline and change SDs. The proposed SD is the length of Σdᵢuᵢ. By the triangle inequality, for any positive λ it is at least λ times the baseline total SD minus Σ|dᵢ − λxᵢ|. The script uses λ = 0.645 for W10 SDs and 0.107 for printed SEs, allowing each rounding error to go against the result. The corresponding unrestricted 2022 check is inconclusive. A [sensitivity analysis at common weights](domains_checks.md) covers both studies.

## A narrower check in another cohort

I predicted positive baseline association and a change correlation below 0.15 in [Doreswamy et al., Methods, Table 2 and S1 Data](https://doi.org/10.1371/journal.pdig.0001416), before reading the workbook values for this analysis. The [public supplement](https://doi.org/10.1371/journal.pdig.0001416.s001), Sheet1 columns F and G, gives total SBMAFRS and the walking item at three visits. I subtracted walking from the total to avoid correlating an item with a score that includes it. This asks about walking versus the remaining 13 items. It cannot test all ten pairs of the five domains.

| NIH ambulatory series | Pearson r at baseline | Pearson r of 12-month changes | Rank correlation of changes |
|---|---:|---:|---:|
| All 10 numeric workbook totals | 0.773 | −0.102 | −0.197 |
| Eight compatible with published 12-month mean and SE | 0.742 | 0.053 | 0.000 |

Five of 15 initial participants were outside this longitudinal subset. The article has eight final totals while the workbook contains ten. The eight-score sensitivity analysis follows this sprint's T13 check. The same cohort underlies CO-04 and the sprint's gait analyses. For every one of 45 possible subsets of eight, change correlation was lower than baseline. It ranged from −0.616 to +0.192. These subsets overlap substantially. At six months the walking-item change was constant, so its correlation could not be calculated. A coarse ordinal item and a small selected sample easily obscure a relationship.

## What to do next

**Current impact 6/10.** Confidence is high in the calculation under the stated assumptions, moderate in the recurring measurement pattern and low in a biological explanation. Do not conclude from these averages that walking, arm use and eating deteriorate independently. Keep distinct patient-relevant domains measured during a trial. [W12](anchors.md) shows why the degree of worsening people report matters too.

**Potential 7/10** if an independent cohort confirms the covariance pattern and shows which changes matter to patients. The most informative release is the component covariance matrix at baseline, after a short retest and for one-year changes on the same people. Include counts at the top and bottom of each score and the number with no change. Split the short retest by same versus different examiner. Link the year-long changes to specific activity limitations and to slight versus marked overall worsening. That would help distinguish measurement noise from persistent differences in progression.

[Assumptions, failed checks, forecasts and rerun instructions](domains_checks.md) · [Code](domains.py) · [Output](domains-results.txt) · [Workbook check](walk_split.py) · [Workbook output](walk_split-results.txt)
