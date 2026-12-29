# Does a smaller muscle response imply more transmission failure?

**The denominator can produce the observed correlation.** If two signals each fall 1 mV, one starting at 4 mV loses 25%, while one starting at 10 mV loses 10%. A larger percentage loss can still matter physiologically. But the percentage correlation alone cannot show that the smaller starting signal lost more voltage or identify the cause.

## A numerical test using an SBMA paper

[Kim et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3543907/) report a Spearman correlation of −0.55 between the baseline trapezius CMAP and percent decrement. Table 1 contains 14 trapezius results including one 3.6% rise. Fig. 1 has 13 visible symbols on a nonnegative decrement scale. All 13 positive table values agree with their ordered heights to within 0.106 percentage points. We carried the increase through a separate analysis.

Let X be the plotted **resting** CMAP amplitude and D the percentage fall. If X is the first amplitude used in the calculation, the signed voltage loss is X × D / 100. Otherwise the product is a proxy. Positive means loss. The first and fifth raw amplitudes were unavailable.

| Rank association with X | Spearman correlation |
|---|---:|
| Percentage loss, 13 symbols | −0.610 |
| Estimated voltage loss, same 13 | −0.038 |
| Estimated voltage loss, omitting each symbol once | −0.322 to +0.126 |
| Percentage loss, adding the rise at any strict amplitude rank | −0.688 to −0.288 |
| Estimated voltage loss, adding the rise at any strict rank | −0.231 to +0.169 |

Placing the rise seventh of 14 in baseline order gives −0.547 for percentage loss, which rounds to the authors' −0.55, and −0.033 for estimated voltage loss. This is one compatible explanation. We do not know the missing baseline. Both horizontal calibrations and both readings of percentage loss give the same main ranks. Even allowing each voltage multiplier to vary by ±10% and each printed loss by ±0.11 percentage points, the product correlation with fixed plotted baseline ranks ranges from −0.280 to +0.055 for strict product rankings. This varies the multiplier, without estimating errors in the ordering of the baseline. [Plot checks](results/historical_plot.csv) · [extra value](results/historical_extra.csv) · [multiplier sensitivity](results/historical_robustness.csv).

## What would the correlation look like if the same losses moved between baselines?

We took the 13 estimated voltage losses and considered every reassignment to the 13 starting amplitudes. We retained assignments whose losses fit within the assigned starting signals. We then divided each reassigned loss by its new baseline and recalculated the rank correlation between baseline and percent loss.

* Of 6,227,020,800 assignments, 5,748,019,200 fit. The **median is −0.609890**, exactly the visible value. The central 95% runs from −0.852 to −0.264. A fraction 0.5087 lies at or below the visible value.
* Holding the rise at the illustrative seventh rank and reassigning only the 13 positive losses gives a median of −0.534, compared with −0.547 in that scenario. The fraction at or below it is 0.4647.

These are **conditional descriptions**, with the losses estimated from the same observations. They are neither independent validation nor probabilities of a biological hypothesis. The center match is specific to this calibration, sample and rank statistic. Reassignments assume exchangeable loss labels subject to a physical bound and ignore measurement error, selection and differences in patients. The conclusion is that a concrete model with no preferential allocation of large losses to small baselines can reproduce the negative correlation. It cannot exclude an actual biological dependence. A proportional loss, shared measurement error, a floor and changes in motor-unit recruitment all deserve consideration. [Exact counts](results/conditional_summary.csv) · [full distributions](results/conditional_hist.csv) · [initial simulation](results/historical_null.csv).

## Does changing units erase the shoulder–hand difference?

A different question. [Tachiyama et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13325735/) give summaries of the **first** amplitude, distributions of percentage drops and no clear within-muscle association with starting amplitude in Table 2. These are different measures in a different series. We did not use their reported correlations as exact Pearson coefficients. We allowed even unfavorable covariance between first amplitude and percentage loss.

Here is a sensitivity scenario, using a ±1 percentage-point envelope around digitized symbols, the separate reported threshold counts and assuming the first-amplitude summaries give mean ± SD in the same observations. Rounding is included. Values are conservative lower bounds, rounded down.

| Shoulder minus hand | Mean % drop difference in pairs, pp | Mean mV loss difference, all measurements | Mean mV loss difference in pairs |
|---|---:|---:|---:|
| Deltoid minus ADM | 3.21 | 0.449 | 0.008 |
| Deltoid minus APB | 3.62 | 0.279 | −0.048 |
| Trapezius minus ADM | 2.05 | 0.216 | −0.150 |
| Trapezius minus APB | 2.13 | 0.045 | −0.236 |

This suggests that across **all available measurements** the muscle differences may survive conversion to voltage. But a paired voltage claim is fragile. Even the 0.008 bound crosses zero when the separate threshold constraints are removed. A negative lower bound means the method cannot establish direction. At ±1.5 percentage points, the paired deltoid percentage difference still exceeds two points on average versus either hand muscle with threshold constraints. The lower bound on the all-measurement trapezius versus APB voltage contrast can fall below zero. Results depend on how amplitude variation was summarized, how faithfully the plotted symbols represent values and which people had paired measurements. [Sensitivity table](results/voltage_sensitivity.csv) · [derivation](methods.md).

**Design implication.** For an analyzed cohort, report paired first and later responses in mV by muscle and the ratio. Use a separate repeated baseline if one exists to examine shared measurement error. Compare the two scales against independently measured fatigue or function in new patients. Voltage depends on anatomy, electrode placement, recruitment and cancellation. Neither scale directly measures the number of failing synapses. A treatment effect on electrical responses would still require demonstration of clinical relevance.
