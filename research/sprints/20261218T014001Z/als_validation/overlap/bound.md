# P55 · From group summaries to a finite ordering constraint

18 December 2026 · AI-assisted, preliminary · [Findings](README.md)

### Inputs and provenance

We inspected [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), Table 1, Fig. 2 and Statistics, and the [original workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx). Save as sbma.xlsx. Fig2 B.D+Fig3 columns A–H contain study contrasts, errors, t, P and above-detection rates. Fig4 A–B identifies the 40 through the [previous extraction](../../als_effects/). The scripts generate row numbers and scaling in weights.csv and verify the relevant effects against the [earlier component extraction](../../als_effects/results/focal_inputs.csv). The mapping uses unique names in each matrix, without asserting that antibody versions and specimen handling match.

For [Chia et al.](https://doi.org/10.1038/s41591-025-03890-6), Fig. 4 and Methods, see the [P52 file link and versions](../methods.md) and [notebook cell 43](../software/). Use the authors’ updated merged measurement file in [Zenodo 18894683](https://doi.org/10.5281/zenodo.18894683), fields ML_cohort, Diagnosis, Age_Collection, Sex, Plasma_collection_tube_type, plate, Assay and NPX. Source under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We derived summary comparisons. Original selection involved evaluation performance. The SBMA list also used both discovery groups. The checks here cannot undo that selection.

From this directory in the full sprint tree, with the [P52 Python environment](../methods.md), use

```sh
mkdir -p rerun
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B orderbounds.py rerun
python -B scores.py chia.tsv sbma.xlsx rerun
python -B weighting.py chia.tsv sbma.xlsx rerun
```

[Score calculations](scores.py) use residual SD with residual degrees of freedom in ALS Training controls. Signs on shared assays and NEFL use published ALS discovery, checked against Training with age, sex and tube. Other six signs use the latter. Both raw and control-residualized ALS orderings are provided. For the adjusted group comparisons, regress raw scaled scores on case and indicated covariates in each subset, dropping constants. Sandwich SE with squared residuals divided by squared one-minus-leverage (HC3), residual-df t quantiles, and exact case-deletion coefficient updates. [Mixture and added-variable checks](weighting.py) use sample SD standardization in Training, scikit-learn logistic regression, L2 penalty C=1. For each evaluation sample compute AUC from all case–control comparisons, with half credit for ties, and paired uncertainty from the separate sample variances of case and control placement differences as in [P52](../methods.md). Also give within-tube, sex and plate comparisons and normal intervals with Bonferroni over 12 additions per subset. Intervals condition on fitted models and ignore between-person plate clustering, repeated exploration, assay choice and earlier selection.

### Derivation for equal-sized groups

Let n denote sample size per group. The calculation requires the same specimens in every contrast, ordinary two-group estimates and conventional pooled SEs. Independence or equal variance in a population is unnecessary for the algebra on the sample. Unequal sizes, repeated models, reweighting and estimates adjusted for covariates require a different derivation.

For a weighted sum, take the signed combination D of the group contrasts. An upper bound S on its standard error is the sum of each absolute weight times the corresponding SE. This is the triangle inequality on the underlying vectors centered within each group. Equivalently, no covariance exceeds the product of its two SDs. Then the absolute pooled t is at least T = |D|/S, and the absolute contrast in pooled SDs is at least T√(2/n). For nonnegative combinations of already signed effects with a common direction, T is a weighted average of the individual absolute ratios with weights proportional to coefficient times SE.

Choose an independent uniform case and control from the observed sample and orient the score so D is positive. The empirical distribution of score differences has variance at most (n−1)S². The one-sided Chebyshev inequality therefore gives a strict ordering fraction of at least T²/(T²+n−1). The finite ordering calculation goes further.

1. Code cases +1 and controls −1. The squared sample correlation of this label with the oriented score is at least T²/(T²+2n−2). Thus a straight line with positive slope predicts labels with total squared error at most 2n times one minus this quantity.
2. Sort observations by increasing score, putting cases first in any tie. Call a case followed by a control an inversion. This includes ties for a conservative lower bound on strict correct order. A nondecreasing least-squares fit of the labels in this order can only lower the line’s error.
3. The nondecreasing fit consists of adjacent constant blocks with increasing case fractions. A block with a cases and b controls costs 4ab/(a+b). If i cases preceded the block, at most (i+a)b inversions are added. Placing all cases first in the block attains this count and preserves its constant fit. Equal-fraction blocks can be merged.
4. Consider positive multiplicities of every primitive (a,b) direction including pure blocks, in increasing fraction order. Index by used cases, used controls and inversion count. Either skip the direction or add its scaled block once. Retain the smallest accumulated error, scaled to integers using the least common multiple of 1 through 2n. Take the minimum over all counts at least k. This gives the least isotonic error compatible with at least k inversions.
5. Eliminate k where that minimum exceeds the straight-line bound. Allow 10⁻⁸ in the error comparison to favor retaining inversions. At n=15 and T≈6.619, at most 45 inversions remain. The result constrains the observed ranking. It does not identify the actual covariance, a population AUC or the performance of a model trained in another population.

[Integer program](orderbounds.py) · [All 226 thresholds](frontier.csv). Verification used every balanced ordering through n=9 per group, computing isotonic fits independently with SciPy. No originality claim is made for this inequality or algorithm.
