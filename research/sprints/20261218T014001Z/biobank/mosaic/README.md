# G17 · What can blood mosaicism add to repeat length?

AI-assisted exploratory reanalysis of published aggregate results, 18 December 2026, 03:53–04:30 UTC. Rechecked at 05:47–05:49. **Repeat length retains an association with two clinical milestones after accounting for blood mosaicism under a standard regression model. Whether mosaicism adds independent information remains unresolved.** A check on the published lines ruled out my first way of estimating that effect.

[Fratta et al., Neurology 2014](https://doi.org/10.1212/WNL.0000000000000507) used peripheral blood. Their mosaicism index (MI) sums the areas of peaks larger in fragment size than the main peak, each exceeding 2% of its area, then divides by the main peak area. This index does not directly measure the fraction of cells with longer repeats. Their analysis of CAG size used 37 in-house measurements and two calibrated elsewhere. They explicitly left the question of an independent onset effect open.

## What survives adjustment

The [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC4075620.1/supp_WNL.0000000000000507_Supplemental_data.docx), Figure e-6, states that the CAG comparison uses the same patients. Assume this holds within each outcome. The main Figure 4D pairing is less explicit. Treat each printed P as a two-sided ordinary simple regression test and each age as measured in years among people with a recorded event. Allow rounding of the last decimal and any common sample size from 5 through 39 **within each pair**.

| Age outcome | CAG P | MI P | Smallest possible R² gain from adding CAG to MI | Largest possible nominal CAG P after MI |
|---|---:|---:|---:|---:|
| First weakness, e-6 | .0038 | .2167 | ≥.1635 | ≤.0399 |
| First handrail use, e-6 | .0008 | .0850 | ≥.1846 | ≤.0253 |
| Disease onset, 4D if paired | .0085 | .0227 | ≥.0398 | ≤.3143 |

Longer repeats correspond to earlier ages in all three pairs. These are bounds on in-sample linear fits, with no multiple-testing correction. They remain conditional on the analysis, including the unreported row counts. At four observations the first two P ceilings rise to .091 and .066. At 15–39 observations they fall to .0123 and .0062. The distinction between general onset and weakness matters.

The full model must explain at least as much variation as the better of the two individual predictors. This yields the [bounds](methods.md) without knowing the correlation between predictors. It gives **no positive minimum gain for MI**.

## Why the estimated MI effect was withdrawn

A natural shortcut combines the CAG–MI result in Figure 4C (P = .0014) with the onset results in Figure 4D. If the three ordinary regressions used the same rows, the product of the MI-on-CAG and onset-on-MI slopes divided by the onset-on-CAG slope would equal the same product and ratio of the respective correlations.

* The P labels require **at least 0.4309** to four decimals for 3–39 rows.
* The aggregate fitted lines give **0.3686–0.3767** across two published image exports, two estimators and five trimming choices. Allowing another 3% error in each slope in the unfavorable directions raises the maximum to 0.4120.
* Different rows, weights, transformations, test conventions or plotted fits could explain the disagreement. The paper reports linear regression in Prism 5.03 without all those details. The mismatch concerns the shortcut. It does not refute the reported marginal associations.

For example, if 4D uses a subset of 4C under the stated model, at most **76.5% of the total centered CAG sum of squares** can lie within that subset. This bounds dispersion. It does not count people. If at least 15 onset rows remain, retaining more than **63.3%** of the dispersion would also preclude a nominal negative MI result at .05 after adjusting for CAG. [Four feasible covariance examples](nested.tsv) show how changing the missing CAG–MI correlation within 4D can preserve all three aggregate slopes and P labels while moving the adjusted MI result from negative through zero to positive. These examples impose continuous moments only.

**Timing can reverse the interpretation.** In a [covariance counterexample](duration.md), a blood marker that changes only after symptoms can have the same adjusted association as a stable predictor. The collection schedule is critical.

**Most useful next evidence.** For each outcome request the common sample size, the three pairwise correlations or a covariance matrix on those rows, definitions of the fitted lines and P tests, age at blood collection and reasons for missing outcomes. A paired prospective analysis would need to address clinical selection, family dependence, duration, recall and censoring. These comparisons cannot establish a biological mediator or support an individual prognosis.

[Methods and reproduction](methods.md) · [Tissue and sequence evidence](tissue.md) · [Sequential forecasts](forecasts.txt) · [Source ledger](sources.tsv)

**Current impact 5/10.** For investigators studying onset modifiers, preserve CAG length as a comparator and collect dates before interpreting a marker measured after onset. **Potential 6/10** if matched summaries and prospective draws distinguish these models. High confidence in the conditional algebra, moderate in its applicability to the paired supplement, low in any specific cause of the panel mismatch.

**04:23 UTC · Alternative statistical test.** At a hypothetical n = 39, holding two ordinary regressions fixed and allowing a third reported P value to come from a different method requires a change in just one implied absolute Pearson correlation of 0.051–0.069 to reconcile the three slopes. For example, the onset–MI magnitude would move from 0.364 to 0.313, equivalent to a two-sided Pearson P of 0.0523. This illustrates a possible explanation. It cannot establish which method was used. [Sensitivity code](alternative.py) · [Prediction](alternative-forecast.txt)
