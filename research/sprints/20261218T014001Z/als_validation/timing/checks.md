# P54 · Reproduce the timing audit

18 December 2026 UTC · AI-assisted, preliminary · [Interpretation](README.md) · [Additional numerical bound](numerical.md)

**Source.** Chia et al. [Fig. 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12532604/#Fig5), [journal JPEG](https://pmc-oa-opendata.s3.amazonaws.com/PMC12532604.1/41591_2025_3890_Fig5_HTML.jpg), [notebook](https://zenodo.org/records/18894683/files/2026-02-20_Readme_03_ML_ALS-FTD_incl_sensitivity_analyses_FOR_PUBLICATION.ipynb) by the study authors, [release 18894683](https://doi.org/10.5281/zenodo.18894683) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We analyzed these graphics locally. Neither the images nor participant-level reconstructions are distributed. See [geometry.py](geometry.py) for checksum checks. The original notebook embeds a losslessly stored PNG of a rendered plot in cell 44. Use zero-based cell numbers. The x and y calibrations are fitted from five and six axis ticks, respectively.

* At 14:09–14:13 the cohort overlap and two fits were examined. P54d was proposed at 14:38 after seeing the code's date variable. P54e's occupancy and line questions followed visual inspection, before numerical extraction at 14:43.
* P54f–g were proposed at 14:44 after observing the line and first counts. P54h came at 14:48 after the first numerical envelope. These are post hoc checks of published results. Several parameters were deliberately varied and the two plots share a source.
* Use Python 3.12 with Pillow, numpy, pandas and scipy. From this directory with the two original files saved as shown, run the following.

```sh
mkdir -p rerun
python -B geometry.py ml.ipynb Fig5_HTML.jpg rerun
python -B certificate.py ml.ipynb rerun
python -B envelope.py ml.ipynb rerun
```

## P54a/c · Conditional regression identities

In cell 42 the fitted score equation contains an intercept, time gap, age, sex and tube, using an ordinary linear fit. Cell 43 supplies the group counts and cell 44 displays the coefficients and model diagnostics. Assume complete data, full rank, conventional two-sided t tests, n = 361, residual df ν = 356, reported slope b = 4.48 and residual sum of squares RSS = n × RMSE². The printed statistics are rounded. For the t statistic of the gap use t = t⁻¹(1−P/2, ν), computed by inverse survival function to avoid cancellation. This gives t = 17.3531 for the notebook.

1. Partial R² = t²/(ν+t²) = .45825. The gain in full-sample R² is t²(1−R²)/ν = .22086. Removing the gap leaves .51804.
2. Residualize gap and score on the other variables. If the residualized gap vector is x, its RMS length is RMSE × |t/b| / √ν = 2.9540 years. Reverse slope = partial R² / b = .1023 years per score unit. Predicting the gap using those covariates and the score in the same people leaves RMS error 2.9540 × √(1−.45825) = 2.1743 years.
3. Cell 64 fits the individual protein regressions and cells 66–68 tabulate separate and combined groups. For example, the NEFL statistics 6.05565 and −3.06619 would give partial R² about .259 and .037 assuming df 105 and 246. The 17 tests per group are selected and correlated. The paper already highlights the sign reversal. Neurofilament may carry timing information even when the pooled score overstates how much has been demonstrated prospectively.

These formulas assume the same rows and ordinary nonrobust variance. Altering those assumptions invalidates the numerical reconstruction. There is no transformation of the displayed score into a probability.

## P54b/e/f · Plot checks

Cell 42 uses a marginal `geom_smooth` with method lm including a confidence ribbon, with annotations from a different covariate-adjusted regression. We excluded panel borders and the black lettering from the line fit. Including lettering contaminated an initial automated fit. Four darkness thresholds per plot agree. For the lower-bound count in [occupancy.csv](occupancy.csv), select strongly purple pixels near each whole-year column within the presymptomatic range. Require a vertical gap larger than the allowed diameter before counting an additional mark. Columns are separated by more than the sum of the strip width and diameter. A 20-pixel span on the notebook image is smaller than twice the vertical distance from score 48 to 50. A witness below 48 therefore forces a center below 50 for these symmetric marks.

For the grey band use its standard mean half-width

```
h(x) = t(.975, n−2) × s × sqrt(1/n + (x−mean_x)^2/Sxx).
```

Here s² is residual sum of squares divided by n−2. Reconstruct the marginal score variation as slope² × Sxx + (n−2) × s². The corresponding SD uses divisor n. In [band.csv](band.csv), vary neutral edge contrast 11–15 in 8-bit channel units, chroma tolerance 6, 10 or 16 and ordinary or soft L1 loss. Fit only clear symmetric columns. Color, clipping, interpolation, antialiasing and the plotting device all affect widths. This is a diagnostic of scale and plausibility. The conditional and integer calculations do not depend on any specific band fit.

**Optional sensitivity.** Subtract the group separation term n × 110/251 × (mean_pre − mean_all)² from each fitted Sxx. The rest is shared between within-group dispersions. Even with mean_pre = −6.35, the largest remaining sum is about 1,507 across this grid. If one accepted that particular upper limit, the 540 squared years in the 20-pixel calculation below would imply within-pre R² ≤ .642. This limit rests on estimating the band, so we prefer the simpler, more conservative bounds.

## P54h · A short certificate with no hidden-score constraint

Assume the 109 UKB purple marks fall at integer years from −14 through −2 with no jitter. One purple mark is off grid. The date construction in cell 3 and plotting description in Fig. 5 support this. Assume a single linear axis, symmetric dots with every accepted pixel at most radius R = D/2 from its center, no purple features other than those dots in the chosen strips and the stated 110 samples. The moderate and wide diameter choices exceed the roughly 12–13 pixels of isolated colored marks. The assumptions are checkable but not guaranteed by algebra.

[certificate.py](certificate.py) has its own image reader. It uses fixed tick calibration to within a fraction of a pixel, a narrow strip about each integer year, and a purple pixel between the −8 and −7 columns which cannot belong to an integer-centered dot. We exclude the surrounding high portion of both strips, which prevents counting the one fractional exception among the mandatory integer marks. The greedy rule requires more than D rows between witnesses. For a given D no mark can account for two chosen pixels. This does **not** require one to know the actual number of obscured marks.

Let x be the vector of integer years and y the **negated pixel row** for each chosen witness. Each corresponding unknown center lies within ±R of y. Squared correlation is invariant to a common affine change of score units. For each possible slope sign work with c = y or −y. For the regression of year on signed score, use an arbitrary intercept and a nonnegative slope. Find integer weights z satisfying

```
sum(z) = 0
sum(z x) > 0
sum(z c) + R sum(abs(z)) ≤ 0.
```

The inner product of z with any possible signed center vector is then nonpositive. For any intercept and nonnegative slope the residual vector e on these mandatory marks has z·e ≥ z·x. By Cauchy–Schwarz, the overall residual sum of squares is at least (z·x)²/(z·z). The other marks can only add error. Use the smaller certificate across signs. The script searches for a weight vector, then checks the conditions and computes the ratio using integer arithmetic and exact fractions. Correctness of a passing certificate does not depend on an optimizer finding the best one.

For m required integer marks,

```
Sxx ≤ sum_required((x+8)^2) + (110−m) × 36.
```

Centering at the true mean can only decrease this quantity. If one accepts mean −6.4 to one decimal, subtract at least 110 × 1.55². Divide the residual lower bound by the variance upper bound and subtract from one. [All 24 checks](certificate.csv) give SSE floors, search coefficients, total bounds and upward-rounded R² ceilings. The fractional point consumes one of the unassigned slots. No hypothetical scores are assigned to those slots.

The result limits an **unadjusted straight-line relation inside the presymptomatic subset**. The original adjusted pooled statistic concerns another model. This distinction drives the study-design recommendation.
