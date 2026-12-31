# Walking, functional score and CK reconstruction

[Interpretation](mobility.md) · [Walking code](walking.py) · [Functional score and CK code](function.py)

Use Python, source files and dependencies as in the [first analysis](README.md). Run both scripts from this directory. They read the two source PDFs directly and save aggregate tables only.

```sh
python3 walking.py /path/to/source-pdfs /path/to/new-results
python3 function.py /path/to/source-pdfs /path/to/new-results
```

### A calculation without linking individual walking distances

The [independent line extraction](stress.md) gives 21 pairs of blood concentrations. Let S0, S1 be those concentrations, D their difference and W0, W1 walking distances. For each visit, consider every possible subset of the nine faster-progressing S1P trajectories of the observed size. All 12 in the slower group are included. Compare the horizontal marginals to both scatterplots for that visit, separately by color, using sorted order. In one dimension this minimizes the largest absolute discrepancy. Use a 5 ng/mL dot tolerance plus the tested line error for levels or twice the line error for changes. One possible subset remains for each visit in the scenarios shown. No walking value is assigned to a particular trajectory.

For an S1P variable X plotted against walk W, let n be the positive-distance count, m the remaining count and N = n + m = 21. Use + and 0 subscripts for the two sets. Adding zeros preserves the sum and sum of squares of W, so Table 1 supplies the positive-distance mean and sample SD after pooling the two groups. Expand from the plotted Pearson correlation to the full unnormalized centered cross-product using

    (n−1) r+ SD(X+) SD(W+) + (nm/N) [mean(X+)−mean(X0)] mean(W+).

Divide by N−1 for the full covariance. In the second term X0 denotes the subset at zero distance, regardless of blood draw. Across the four plots,

    cov(D, W1−W0)  = cov(D,W1) − cov(S1,W0) + cov(S0,W0)
    cov(S0, W1−W0) = cov(S1,W1) − cov(D,W1) − cov(S0,W0).

Use the two left panels' vertical marginals, appending zeros. By the rearrangement inequality, pairing equal ranks within group minimizes the variance of differences and reversing the order maximizes it. Divide the covariance by the two SDs across all extremes. At nonzero tolerances, include ±0.005 m rounding in the printed means and SDs and ±0.0005 in printed r. Bound perturbations to any SD by the maximum coordinate error times √(n/(n−1)), using the relevant sample size. For differences, coordinate errors add. The central calculation treats the printed summaries as exact for arithmetic, without assuming those central values are jointly attainable.

### Calculation using both plots at each visit

For each horizontal S1P reading, find blood trajectories compatible with its color and x position. For the other panel at that visit require a different plotted point for each selected trajectory, the corresponding x and color, and vertical agreement within twice the per-reading walking tolerance. Enumerate all such assignments allowing unplotted trajectories to have zero distance. Use the mean of both vertical readings for each positive distance. For the central estimate use a 5 ng/mL screen on each horizontal discrepancy. For outer limits allow a further e ng/mL for each of the two blood draws from Fig. 4. This compatibility check deliberately permits some combinations that may not satisfy all simultaneous constraints.

For any centered vector u, an error vector with length at most L can rotate it through at most arcsin(L/‖u‖) if L < ‖u‖. This follows from the right triangle between the origin, u and a tangent point on the ball of radius L around u. Centering is a contraction and the coordinate bound h gives L ≤ √N h. Add the two possible rotations to the observed angle between centered changes and subtract them in turn. Clip angles to [0, π] and take cosines. Use h = 2e for the blood difference, h = 6 m for the walking change. This includes changes within an observed layout as well as alternate layouts.

### ALSFRS-R and CK

Use the blood trajectories from Fig. 4 and the vertical score multisets from the earlier [functional bounds](../../../biomarker-cross-checks/clinical.py). Compute a colored-disk score at each predicted horizontal location and each candidate vertical value. Add the scores from the two panels at the visit. Allocate the integer ALSFRS-R multiset to maximize total match within color and visit by linear assignment. Verify the progression definition afterward. Verify all four correlations and all group means and SDs. The assigned scores are unchanged across the six tested chroma thresholds (30 to 70).

For CK, maximize the same joint image score over a broad integer grid for each blood trajectory. The original units exceed the resolution of the graphics. Estimates at the central threshold reproduce group means and SDs to within 1.5 U/L. Between thresholds 30 and 60 no re-read changes by more than 5 U/L, while at threshold 70 one or more estimates change by as much as 214 U/L. CK is the lower-confidence extension. The two printed follow-up correlations are rank correlations. The text describes a significant association for the change comparison but prints p = 0.265 for ρ = −0.255. Use the numeric pair. See [threshold checks](results/function_sensitivity.csv).

All group mean contrasts use two-sided independent Welch comparisons. The adjusted models use ordinary least squares with intercept, group, the indicated initial outcome, and optionally initial S1P. Intervals use the usual residual variance and t critical value. The alternative formulas and cutoff checks are exploratory, without model-selection or multiplicity adjustments.
