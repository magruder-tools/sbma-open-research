# How much would the two missing results matter?

[First estimates](README.md) · [Follow-up questions](followup.md) · [Supplementary checks](stress.py) · [Trajectory extraction](lines.py)

### What changes when observations are missing?

The layouts permitted at ±5 ng/mL give a unique complement to each of the four respiratory panels. Subtract S1P change from final S1P to get the unplotted starting level for one incomplete pair, and subtract starting S1P from final S1P to get the unplotted change for the other. The resulting S1P summaries can be verified independently of any imputed FVC outcome, as shown below.

For the two unobserved lung measurements, enumerate all pairs of integer values in each stated scenario. These are sensitivity analyses conditional on the graphic estimates. No missing value is treated as known. All changes are from the first visit to year three. The change limits apply only to the two people with one missing FVC value.

| Assumption about missing FVC (% predicted) | Completions | r between the two changes | r for starting S1P vs FVC change |
| --- | ---: | ---: | ---: |
| Within each visit's observed range | 1,496 | 0.315 to 0.452 | −0.274 to −0.120 |
| Up to 10 percentage points in either direction | 441 | 0.367 to 0.452 | −0.219 to −0.072 |
| Up to 30 points | 3,721 | 0.171 to 0.452 | −0.267 to 0.073 |
| Up to 50 points | 10,201 | 0.051 to 0.452 | −0.279 to 0.138 |

The sign of the tracking estimate holds across these scenarios, but the size can approach zero. People unable to perform spirometry may fall outside the measured range. The [full grid summary](results/missing.csv) includes adjusted correlations. Grid counts have no probabilistic interpretation. None of these scenarios incorporates selection into the study or differences in measurement practice.

### Did a blood test add useful information?

Fit ordinary linear regressions to estimate the final FVC of each apparent complete pair using the other 18, cycling through all 19. The result below is a diagnostic on the same study used to select S1P. It cannot demonstrate out-of-sample utility in a new population. All errors are FVC percentage points.

| Information supplied | Mean absolute error | Median absolute error | Root mean squared error |
| --- | ---: | ---: | ---: |
| Starting FVC alone | 6.09 | 3.90 | 8.10 |
| Add starting S1P | 6.48 | 4.51 | 8.59 |
| Add S1P change to starting FVC | 5.40 | 4.25 | 7.22 |
| Add both starting S1P and S1P change to starting FVC | 5.77 | 5.17 | 7.57 |

Only the first two models use information available at baseline. Measuring S1P again may help with some large errors, yet the median absolute error is higher in every model with a blood test. See [all models](results/estimate.csv). No model here justifies replacing spirometry or making a patient-level decision.

### A numerical question for the original team

Two routes yield a similar fast-group SD of percentage change in S1P. Reassembling the four respiratory plots gives **21.23 percentage points**. Fitting just the dashed segments in Fig. 4C independently gives **21.21**. Table 2 prints **23.2**. Both reconstructions recover the reported mean of approximately −23.8%, and the slow-group SD of 39.6. All 12 reconstructed group minima, medians and maxima for concentrations from the respiratory graphs are within 0.61 ng/mL of the printed values.

In the independent check, the program votes for lines in a grid of endpoints, refines each by locally weighted least squares on grayscale pixels and removes pixels near the fitted line before searching for the next. Only the region between the end markers is used for fitting. The 21 resulting pairs of concentrations are then compared to the respiratory plot estimates by optimal assignment within each group. The largest endpoint discrepancy is under 1.3 ng/mL for either grid step.

Perturbing each independent line endpoint by up to 5 ng/mL yields a maximum fast-group SD of 22.99 points, rounded upward. A tolerance of 6 permits the printed 23.2. The bound assumes the correct lines, end axes, denominators and formula. To maximize SD, compute the extreme percentage changes for each line and evaluate the convex SD at all corners of that box. To minimize SD, optimize a common center with each allowable change projected to the closest point to that center.

On the printed numbers, Welch's two-sided p ≈ 0.048. On the graph reconstruction p ≈ 0.043. **The discrepancy makes little difference to the interpretation.** Ask the team to check the SD definition and transcription before citing a correction. The larger concern is that 13 of 21 single omissions bring the reconstructed percentage-change p to at least 0.05. In the same graphical data, absolute and log-ratio changes give p around 0.064. Scale and influence matter, and all these contrasts reuse outcome-defined groups.

[Table 2 checks](results/table2_checks.csv) · [Independent line check](results/line_check.csv) · [Endpoint error scenarios](results/line_errors.csv) · [Group comparisons](results/group_changes.csv) · [Printed Welch calculation from earlier work](../../../biomarker-cross-checks/results/s1p_welch.csv)

### Reproduce

Use the same PDFs and environment as in the [first analysis](README.md). The scripts save only group summaries and diagnostic statistics.

```sh
python3 stress.py /path/to/source-pdfs /path/to/new-results
python3 lines.py /path/to/source-pdfs /path/to/new-results
```
