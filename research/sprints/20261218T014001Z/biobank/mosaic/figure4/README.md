# G19 · Could age still matter for repeat variation in muscle?

**18 December 2026 UTC · AI-assisted, preliminary, conditional figure analysis.** [Earlier tissue analysis](../tissue.md) · [UK blood study](../README.md)

**Yes, for muscle.** The 1999 study found a strong relationship between CAG length and variation in repeat size within a tissue, but a weak relationship with age at examination. Its data could still be consistent with a large positive age association after adjusting for CAG length. **Skin gives a more restrictive answer under one plausible reading of the figure.** That reading makes a strong hidden age association unlikely in this small skin sample. Neither tissue can tell us when the differences arose. For a study of ongoing change, measuring age and repeat variation together in the same muscle over time would be more informative than another marginal blood correlation.

## Why the missing correlation matters

[Tanaka et al., AJHG 1999](https://doi.org/10.1086/302578), Methods and [Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC1288267/#FG4), plotted an integer tissue score against CAG length and, in a separate panel, age at examination. The score counts sufficiently high peaks longer than the main repeat. The paper reports Pearson correlations of .764 and .344 in muscle, .715 and .134 in skin. The missing correlation is between age and CAG length within each tissue. Assuming common samples, it determines how much age contributes after adjusting for length.

**05:47 · G19a prediction.** The common score axis should constrain the missing correlation beyond the bounds from two marginal correlations. I expected that it would still leave a nominal age association unresolved in muscle. The following graphical conventions were developed after inspecting the images.

## One disagreement between the two skin panels

**05:50–05:52 · G19b–c.** The [original PDF, fifth page](https://europepmc.org/articles/PMC1288267?pdf=render) and the [PMC image](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/e9d7/1288267/d5f9ad21feeb/AJHGv65p966fg4.jpg) show the same figure. Each edition was inspected and analyzed. With both axes rounded to integers and a wide connected mark counted twice, the two muscle panels have matching score frequencies. In skin, C has five of ten scores at or below eight, D has four. Three of four correlations round to the published values.

| Panel | Published r | Computed with wide marks counted twice |
|---|---:|---:|
| A · muscle, repeat length | .764 | .76406 |
| B · muscle, age | .344 | .34352 |
| C · skin, repeat length | .715 | **.70674** |
| D · skin, age | .134 | .13399 |

Suppose one apparent overlap at score eight in C instead represents a single count and a single-looking mark at eleven hides an overlap. That change preserves the repeat-length distribution, matches the score frequencies in D, and gives **.71459**, rounding to .715. Different inclusions, plotting offsets or an ambiguous image could also explain a mismatch. The calculation does not correct the paper. The muscle age P still differs slightly from the Pearson test implied by the printed r, as [G18](../tissue.md) reports.

**05:55–05:56 · G19e challenge.** Ignore width altogether. Allow hidden duplicates at every occupied mark, keeping the published tissue totals. There are 560 ways to distribute three missing counts across 14 muscle length marks and 120 ways to distribute two across 15 muscle age marks. Only nine and two, respectively, reproduce their displayed correlations within ±.0005. Exactly **two pairs of frequency tables** also agree on the score counts. For skin, one of nine possible length tables agrees with the published correlation and the age panel. Its frequency shift is the one above. This test was predicted after seeing the first discrepancy. [Multiplicity sensitivity](g19_multiplicity.csv)

## Which conclusions survive?

**05:52–05:56 · G19a,d–e.** These ranges are algebraic constraints on sample statistics under the display assumptions. They are neither estimates of population effects nor confidence intervals.

| Tissue and inputs | Allowed age–CAG correlation, approximately | Range for age vs score after CAG adjustment |
|---|---:|---:|
| Muscle, two printed correlations alone | −.343 to .869 | −1 to 1 |
| Muscle, conditional frequency bounds | −.182 to .448 | **.002 to .761** |
| Muscle, allow ±.005 in both correlations | −.236 to .509 | **−.082 to .823** |
| Skin, conditional frequency bounds | −.044 to .005 | .187 to .237 |
| Skin, broad score bands of at least three | −.104 to .429 | −.273 to .299 |

* **Muscle.** Even the exact display scenario spans a negligible result and a large positive one. Moving to the .005 tolerance or allowing small errors in plotted ages removes any case for a guaranteed positive sign. No claim about aging follows.
* **Skin.** Even the coarse sensitivity gives an absolute adjusted correlation below .420 when every displayed age may differ from the true age by up to one year, with score and CAG counts fixed. Under the usual partial-correlation t test with seven degrees of freedom the nominal two-sided P is then above .26. This bound depends on the graph representing the same ten samples and on the integer score convention. A small sample provides little information on the true population effect.
* **Multiple checks.** Of 18 combinations of edition, threshold and smoothing width, 17 gave the same four integer display correlations. One web-image setting counted 18 instead of 17 muscle observations. The two editions may share source pixels. The skin result requires a graph interpretation learned from these data. Keep the [less restrictive original bounds](../tissue.tsv) if any key assumption is in doubt. [Render checks](g19_render.csv) · [All mathematical bounds](g19_bounds.csv)

**Current impact 5/10** for deciding whether an older age analysis rules out a masked relationship in muscle. **Potential 6/10** if a directly reported within-tissue correlation changes which tissues or ages are sampled in a prospective study. High confidence in the conditional algebra, moderate in the graphical checks, low in biological generalization. The smallest useful missing statistic is the correlation between age and repeat length on the exact same rows in each pair of panels. Longitudinal information, assay sensitivity and tissue composition remain essential to a biological timing claim.

## Reproduce the aggregate calculation

Use Python 3.12, NumPy, SciPy, Pillow, PyMuPDF and requests. [g19.py](g19.py) checks two source hashes, uses only aggregate counts and moments, and exports no images or panel coordinates. A fresh source retrieval and rerun reproduced all three output files.

```sh
python3 -B g19.py /path/to/cache /path/to/new-output
```

The code thresholds each panel, removes thin lines by morphological opening and counts connected marks. It uses the tick centers to map each axis. A component wider or taller than 16 pixels at the PDF resolution is a candidate double in the first check. The exhaustive check ignores this rule. Integer vertical values are a working assumption. The continuous sensitivity uses continuous vertical positions and still rounds the count axis. No age is paired to any CAG measurement.

**Bounds.** Within a group with n samples, if a exceed one threshold and b exceed another, between max(0, a+b−n) and min(a,b) exceed both. Summing these limits for all pairs of integer thresholds bounds the cross-product of the two shifted variables. We use a common offset of 40 for both axes, which cancels from the covariance. Subtract the mean term, divide by the two centered norms and intersect with the correlation-matrix bounds. A separate Cauchy check bounds the covariance using only means and within-score variances. The coarse calculation intersects all bounds for contiguous score partitions with at least three observations per band. Each is a simultaneous mathematical restriction, without a choice of cutoff for significance.

If u is the age–length correlation and p and q are the score correlations with length and age, the adjusted age correlation is (q−pu)/√[(1−p²)(1−u²)]. It decreases with u here. For age error bounded by d years per observation the perturbation of the age vector after projection on length and an intercept has norm at most d√n. Divide by the smallest possible residual age norm to get a relative error e. For e below one the direction changes by at most arcsin(e), so the absolute change in any correlation with a fixed unit vector is at most 2 sin(arcsin(e)/2). All listed bounds take the worst case over compatible frequency tables. This cannot protect against different participants, wrong scores or additional invisible marks at unoccupied locations.
