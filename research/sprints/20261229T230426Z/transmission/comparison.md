# An external challenge to the denominator explanation

**Decision.** Keep the direction of every response. The SBMA plot in [the voltage analysis](scale.md) contains only decreases. In a second disease, a hand-muscle result looked similar for percentages and mV when all visible marks were used. It looked quite different after restricting attention to decreases. That selection changes the scientific question.

These are targeted comparisons in amyotrophic lateral sclerosis (ALS). They do not validate an SBMA biomarker. [Alanazy et al. 2017, §2.2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5698864/) explicitly describe how small changes in low-amplitude signals can cross a percentage threshold. [Ueta et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11303971/) examine how much of a drop is already present by the second or third response. This is another muscle-dependent feature. [Fujii et al. 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11909418/) plot progression against decrement and recode values below 5.5% to 5 in their analysis. We cannot recover the required signed relationship from that plot.

## The counterexample

[Wang et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5430284/), Fig. 1, plot the first CMAP and percentage drop from first to fifth in a series of 54 people with ALS. Testing used 3 or 5 Hz. We extracted visible circle centers at five image cutoffs. The table shows ranges across the five readings. Positive drop means the signal fell.

| Muscle and marks included | Visible marks | Rank correlation with percentage drop | With estimated mV drop |
|---|---:|---:|---:|
| ADM, all | 50 | −.481 to −.477 | −.464 to −.461 |
| ADM, only decreases | 27–28 | −.372 to −.323 | +.182 to +.275 |
| Trapezius, all | 35–37 | −.134 to −.092 | +.257 to +.271 |
| Trapezius, only decreases | 30–31 | −.170 to −.139 | +.365 to +.380 |

The signed ADM result contradicts the expectation of a substantial shift toward zero. **Most of the association comes from which signals rise or fall.** For the middle image cutoff, the component attributable to direction is −.414 out of −.480 in percentage units and the same −.414 out of −.464 in mV, before a small tie correction. Reclassifying all observations within one percentage point of zero in every possible way leaves the direction component between −.491 and −.294 across readings, holding the measured baseline ranks fixed. At two points it can cross zero. Geometry cannot tell us whether the small rises are technical or physiological.

The trapezius shift is visible, but allowing the obscured or missing marks arbitrary ranks leaves the voltage sign uncertain. [All readings](results/als_scatter.csv) · [direction and size](results/rank_components.csv) · [near-zero sensitivity](results/sign_sensitivity.csv).

### What the plot can support

Wang's Results give −.484 for the hand comparison (labeled ADR there), while the Fig. 1A caption gives −.722. The Results mention 54 ulnar and 20 median nerves. Table 3 gives 52 and 10. We see only 50 ADM symbols and four >5% rather than the six reported. The first amplitude and the plotted drop appear on the relevant axes, but symbols can overlap and plotted populations can differ. In the trapezius there are at most 37 detections against 38 reported. At the middle cutoff only 19 reach 10% against 23 in Table 3, a gap that one extra point cannot fill. We therefore treat these as measurements of the figures, with no assumption that we have recovered the studies' data.

If those 50 hand symbols represent distinct observations, moving each center by up to three pixels on either axis and allowing as many as four additional observations at arbitrary ranks gives a **conservative strict-rank range from −.635 to −.130** for percentage loss. The numerical text value is compatible. The caption value requires something beyond that scenario, such as different observations, a different analysis or a reporting issue. The signed mV range is −.635 to −.101. [Bounds](results/als_missing.csv). No resolution of the publication discrepancy is claimed.

## A check that does not require separating overlapping symbols

[Shang et al. 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7059024/) report 150 ALS participants. The mutually exclusive interpretation of the bins of Table 1 gives 62 trapezius and three ADM measurements with at least 10% loss. With 62 positive in either muscle, all three ADM positives must also be trapezius positive, if both readings are complete and the same definition applies.

Fig. 2 shows signed changes. The negative tail reaches about −30% for trapezius and contains the ≥20% decreases, while the text describes positive correlation with the plotted measure. We interpret **negative plotted values as losses** here. Suppose the displayed lines are ordinary least squares with an intercept, Y = mX + h + error, fitted to the same 150 measurements as the two groups in Table 2. Orthogonality gives mean estimated loss in mV = −[m E(X²) + h E(X)] / 100. Table 2's subgroup sizes, means and sample SDs determine both moments. This calculation does not use the reported Spearman r as a Pearson coefficient.

| Muscle | Implied mean percentage loss | Mean estimated loss, mV | Error from ignoring covariance, mV, estimated minus naive |
|---|---:|---:|---:|
| Trapezius | 8.647 | 0.668 | −0.062 |
| ADM | 0.783 | 0.042 | −0.030 |

The regional contrast is compatible with both scales. This is a **conditional cross-check**, without a sampling interval. The methods mention both baseline-to-negative peak and peak-to-peak, and mention selecting a side using amplitude. If X is a different amplitude from the percentage divisor, the product may only be a proxy. The fitted-line method is assumed. [Rounding scenarios and raw moments](results/als_moments.csv).

## Why the result changes

For positive baselines X and strictly positive percentage drops D with no ties, a pair with X₁ < X₂ and D₁ < D₂ necessarily has X₁D₁ < X₂D₂. Multiplication by X can remove inversions but cannot create new ones. Spearman correlation with X can only stay the same or rise in that restricted sample. Thus the **direction** of the shift in the 13-point SBMA plot is mathematically expected. Its size and the [conditional distribution](scale.md) are the informative checks. For an all-rise subset, the inequality reverses on a signed loss scale. Pairs with opposite signs preserve their ordering.

For a reproducible separation of direction from size, center the midranks of X and signed loss about (n+1)/2. For each group of rises, zeros and falls, replace each response rank by its group mean. The resulting rank product with X, divided by n(n²−1)/12, gives the direction component. Compute the remaining rank product within each group. The sum of all terms times the tie correction gives Spearman correlation. Multiplying by a positive X preserves each sign group. The direction term before tie correction is therefore unchanged. The optional local [response summary](response_summary.py) implements this with a separate predictor if an independent baseline is available. The output describes measurements only. Use consistent definitions and review small cells for privacy before sharing.

### How to check the sensitivity calculation

[external.py](external.py) uses a distance transform, local maxima inside the symbols, and fixed tick calibrations. The five grayscale cutoffs and three levels of position uncertainty test ambiguity. A sign, frequency or component from visible marks must not be interpreted as a population estimate. [signs.py](signs.py) calculates components for the two plots. [rank_bounds.py](rank_bounds.py) allows all strict rank reversals permitted by coordinate intervals. In the rank product, reversing one pair on one axis changes the linear term by the difference of its two ranks on the opposite axis. Bound these contributions by their favorable or unfavorable sums and bound the product of rank shifts by the sum of products of maximum individual shifts. This overcounts incompatible reversals.

When adding observations, the weighted inversion sum of existing ranks can only increase or stay fixed. Applying the same argument to reversed responses bounds the other end. If an n-point strict Spearman range is [a,b] and the final size is N, set q = n(n²−1) / [N(N²−1)]. The new interval is [−1 + (1+a)q, 1 − (1−b)q]. Appending concordant or discordant extremes attains the respective bounds for a fixed strict ranking. The code checks this against small permutations and checks the position bounds on random small interval orders. These calculations condition on the marker detections being real, distinct observations. They cannot repair duplicated marks, cropping, unknown ties or changed source populations. [Replay instructions](methods.md).
