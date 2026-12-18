# P61o–s · Calculation notes

[Findings and sources](mixture.md) · [Human panel audit and inputs](README.md) · 18 Dec 2026 · Exploratory AI-assisted analysis

## A common order with unknown overlap

Let the assays draw from two pools, controls and cases. If the controls in assay 1 and 2 number n and m out of at most N individuals with one observation each, at least max(0, n + m − N) are common. Apply the same rule separately to the cases. This is conditional. Shared recruitment centers alone do not establish a pool. Multiple samples per person, uncertain labels or different pieces containing different proportions can invalidate the comparison. We only use the pool assumptions to choose sensitivity scenarios, and also report the full range of positive overlaps.

Suppose a single scalar fraction determines both marker readings, each via a nondecreasing function. No linearity is required. Positive constant changes of units are immaterial. At a given overlap the shared samples must admit a common weak order. We allow each reading z to be replaced independently anywhere in [z/f, z f], with f ≥ 1. This tolerance can include residual biology outside the one-variable model. No stochastic error law or prior is imposed.

1. Enumerate all strings of control and case labels with the requested counts. A string specifies an order on the latent score.
2. For each assay separately try every subset of the two groups. Within each label place the values in sorted order. Exchanging an inverted pair with the same label cannot make a feasible ordered assignment infeasible, since the lower and upper interval limits both increase with the reported value. We also enumerated **all within-label permutations** for the SLN–SERCA1 comparison.
3. For a candidate vector of logged readings v in that order, a nondecreasing vector within distance d exists exactly when every earlier lower bound is no higher than every later upper bound. Equivalently, d must be at least half the largest drop from the running maximum, taking zero if there is no drop. Sufficiency follows by setting each value to the running maximum of lower bounds.
4. For each label string, minimize d over subsets independently in each assay. Take the larger of the two requirements, then minimize across strings and exponentiate. This allows **any** unknown within-group pairing. It does not report one. At a tie use weak ordering, or view the limit as an infimum for strictly increasing functions.
5. [Python](ordering.py) and a [separate R check](ordercheck.R) agree on all 16 thresholds. The R program tests feasibility just above and below each candidate by placing the smallest remaining feasible within-group value as low as possible. At f = 1 only an upper check is required.

A second, simpler bound counts forced discordance. Pick the lowest observed SLN cases and highest controls for the stipulated overlap, and count ratios greater than f². In SERCA1 use the largest cases and smallest controls to minimize ratios below 1/f². At least the sum of those two counts less the number of common pairs, floored at zero, must disagree under any pairing. This can be conservative. The reported 1.5-fold counts are **lower bounds**, with pairs sharing specimens.

[Panel sensitivity](panel.py) uses all ten marker pairs at maximum overlap and, where positive, minimum overlap in pools of seven and six. For opposite monotonicity invert one positive marker. For absolute tolerances replace the logged observations by each observation divided by the arithmetic mean over both groups for that marker, and omit exponentiation. A common nonnegative floor preserves the order for nonnegative readings. CASQ has zeros, so we do not use multiplicative tests for comparisons with CASQ. The use of a maximum common subset is deliberately demanding. Subsets are chosen separately for each pair, and are not fitted as a joint five-marker assignment.

## Scale constraints

**P61o.** For two compartments with fixed nonnegative concentrations, let p and q be the shares of the falling compartment in controls and patients. A marker's disease/control fold is a weighted mean of q/p and (1−q)/(1−p), with weights equal to the component shares of that marker in controls. For reported folds a < 1 < b, require q ≤ ap and 1−q ≥ b(1−p). The minimum of p−q occurs where the two constraints meet, at p = (b−1)/(b−a) and q = ap. A linear program verifies these solutions. Vary both folds by factors of 1, 1.25, 1.5, 2 and 3 toward one while they continue to straddle one. For more than two positive baseline components, a weighted average ≥ b requires some component to increase at least b-fold. A newly appearing compartment is an obvious escape. The calculation assumes a shared underlying mixture and amount basis. It is a benchmark only for this antibody panel.

**P61p,q.** Using the public [Fig. 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC3865254.1/pone.0084304.g005.jpg), estimate type IIa/I by the ratio of filled to open bar heights within each panel. The [script](mixture.py) uses grayscale thresholds 85, 110, 140, 170, 195, avoids the error bar stem and repeats with independent ±1 and ±2 pixel height uncertainty. At zero extra error the ratio of the larger to the smaller contrast is 1.030–1.048. The outer bound 1.252 covers the reading settings. It is **not** a confidence limit. Participant effects, sampling variation, assay performance, disease and age are unbounded in this exercise.

If a marker S and pump A both have fixed profiles, S/A in a mixture is a weighted mean of the type-specific S/A ratios, the weights proportional to A contributions. This requires positive A wherever S occurs. The spread of two such ratios equals the larger of the type IIa/I contrasts divided by the smaller. It bounds the factor by which any reweighting can change S/A. This also applies to ratios of sums over a common subset. Ratios of measured group means with marker-specific loading references need not meet this bound. For a shared sample the measured S/A also contains the relative reference factor, here proportional to calnexin divided by Ponceau S. The plausible variation in that factor has not been measured.

For a subset shared by both assays, the ratio of folds equals (mean patient S × mean control A) / (mean control S × mean patient A). Without a specimen map its minimum uses the lowest available values in both numerator groups and highest in both denominator groups at fixed counts. The maximum reverses them. All subsets were also enumerated, with an independent R check of 32 endpoints. The residual multiplier column divides the lower endpoint by the graph-reading ceiling under the restrictive transport assumptions. It is not a measured loading error.

**Antibody caution.** In [Fajardo](https://pmc.ncbi.nlm.nih.gov/articles/PMC3865254/) see Fig. 1 and the Results on nonspecific binding precluding SLN localization by immunostaining. In [Marchioretti](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902403/) the SLN antibody reference 54 leads to [Voit, immunoblot methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5648780/), reference 33, then [Babu, antibody characterization and Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC2706541/). The protocols point to overlapping C-terminal epitopes. The antibody lot, transfer, migration and species context cannot be assumed identical. Independent confirmation should establish specificity and quantitative range.

## Replay

First follow the [panel instructions](README.md). From this directory with the same packages and cache run

```sh
set -e
python -B ordering.py cache results
python -B panel.py cache results
python -B mixture.py cache results --fetch
Rscript ordercheck.R cache results
python -B figure.py results results/order.svg
```

The new download is the Fig. 5 reference chart, checked by hash. Six output tables contain derived constraints and sensitivity summaries. No individual expression values, assignments or clinical metadata are written. The [historical check](mixture.md) was direct reading of the original JNNP report and later primary papers, not database inference.
