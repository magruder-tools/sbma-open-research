# Does elapsed time in the tube fit the SBMA differences?

AI-assisted, preliminary · 18 December 2026 UTC · [Earlier handling result](../handling/) · [Blood counts](../counts/) · [Platelet-associated variants](../platelets/)

A timed Olink study predicts which SBMA contrasts are far apart. **Short delays alone look small compared with many point estimates.** The more aggressive the allowance for measurement uncertainty, the less we can rule out. Timing, platelet biology and assay response are intertwined. Neither cohort’s actual processing time is measured here.

## R18a/b | The earlier the delay, the weaker the relationship

**Forecast 11:53 and definitions 11:58, result 12:00.** [Savage et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8169801/), Figures 1A and 3 and STAR Methods, found changes related to platelets and other cell activity in whole blood standing at room temperature. The first experiment used three healthy and three lupus donors at 2, 4, 6, 8 and 18 hours. The second used four healthy donors at 2, 4, 6, 10, 14 and 18 hours. These are repeated conditions. They fit nonlinear time models and reported separate estimates for two experiments when the changes differed significantly.

Match 703 of 920 names to the SBMA screens. Define the **gap** as the NIH log₂ case–control difference minus the UCL one. For a common ranking, average the two estimates equally where separate models were reported. Coefficients refer to change since hour 2. The grid includes interpolations where the sampling times differ.

| Time since draw | 4 h | 6 h | 8 h | 10 h | 14 h | 18 h |
|---|---:|---:|---:|---:|---:|---:|
| Spearman correlation with gap | .290 | .333 | .367 | .364 | .383 | .394 |

- We expected at least .30 at 18 h and positive correlations within at least three blood-cell quartiles. The quartile results are +.095, −.032, +.204, +.526. Both predictions hold, with a concentration in the upper group. The 100 largest increases at 18 h give 86 higher in NIH cases and lower in UCL cases, median gap +.889. The closest hundred to zero give 30 and +.102. At 4 h, the counts are 75 and 36.
- For the 458 common-model targets the 18 h correlation is .181. For 245 with separate models the two correlations are .603 and .493. Their own rank correlation is .795. This subset was chosen on between-experiment differences. The two lists of effect estimates involve some of the same fitted terms and all the same SBMA contrasts.
- The correlation is .343 among 618 with adjusted P ≥.05 at both sites and .383 across 763 matches after removing punctuation and case. Only 15 exact matches are newer-panel targets. Among 110 exact matches in the [original two platelet-related lists](../platelets/), rₛ = .629 versus .215 for 593 others. Simultaneously accounting for blood-cell and demographic variance terms, platelet-related lists, panel, dilution, UKB detection and CV leaves .157 overall. These are covariates of assays.
- Seven of 40 same-direction joint hits and one of six opposite-direction hits match exactly. EDA2R, RGMA and HSPB6 have fitted 18 h changes of −.0101, +.0028 and +.008 log₂ units. THOP1 is +.074 versus −.221 in separate fits. CA3 is +.585 versus +.121. NUDT5 is +.908 versus +.707. Older assays need not be quantitatively exchangeable with later panels.

## R18c | An upper bound and a common timing model

**Forecast 12:06 after the ranks and named examples, results 12:07.** Suppose the disease difference is the same at both sites and time effects transfer additively. The mean effect for any group can be a mixture over the reported grid. Subtracting controls from cases and then subtracting the two sites cannot exceed **twice the range** of the response curve in absolute value. This is a mathematical bound under the stated assumptions. For the more permissive calculation, include the extrema of both experimental curves and allow rounding.

| Latest hour allowed | Outside mean-curve bound | Outside either-pilot envelope | Outside after simultaneous uncertainty allowance |
|---|---:|---:|---:|
| 4 | 653/703 | 610/703 | 0/703 |
| 18 | 411/703 | 341/703 | 0/703 |

For NUDT5 the gap is +1.105. At 4 h maximum shifts are .108 using the averaged curve and .486 allowing either pilot. Its point estimate first fits at 18 h on the averaged grid and 8 h using both. This does not estimate a minimum real delay. For uncertainty we reduce the absolute observed gap by a critical value times the sum of the two site SEs, and expand every time coefficient outward by that multiple of its SE. Bonferroni across 7,094 site and source contrasts gives a normal critical value of 4.49. A heavier-tailed sensitivity also leaves no guaranteed violation. The marginal error models, time-model selection and assay transfer remain unverified.

**Could one time distribution fit all assays?** Write a pair of case–control timing contrasts as twice the difference of two probability mixtures over the available times. This is exact for a common additive grid because the four distributions can be paired and averaged. We fitted the mixtures by constrained least squares. Hold out one panel family at a time, grouping earlier and newer versions together. With a common intercept, the reduction in squared error over an intercept-only fit was 9.5% up to 4 h and 23.2% up to 18 h. The 18 h reductions were 28.6% or 19.8% using separate pilots where available. With the mean curve and common intercept the reduction was 44.0% within the two-locus group versus 11.2% outside. Fits across held-out assays share donors and cannot estimate how much bias was actually due to timing. The less-than-half forecast concerns this particular loss and comparison.

## R18d | Weaker evidence in a second study

**Forecast 11:53, result 12:08.** [Huang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8554621/), Experimental Procedures, plasma Figure 1 and Supplemental Table S2, used three healthy and three multiple sclerosis donors at <1, 24, 48 and 72 h. Compute the relative change at 24 h using the authors’ linear, exponential and Gompertz equations. Among 30 exact name matches the correlations with the gap are +.352 in healthy and +.173 in multiple sclerosis. With 50 punctuation- and case-normalized matches they fall to +.213 and +.095. Restricting to linear models gives .000 and −.164 on the corresponding exact subsets. The 4–18 h calculations for this study are interpolation. Small samples and different targets make this weak support.

**R18a 7/10, b/c 6/10 and d 4/10.** High confidence in reproducing the ranks and algebra, low confidence in transport of magnitudes. Potential 8/10 if a prespecified processing comparison changes a replication decision. Match actual times, tube types, temperature and platelet handling within site and case status. A short, balanced split using the actual assays would be more informative than assuming these coefficients generalize. A disease-by-preparation interaction could violate the entire additive model.

## Reproduce

We inspected the primary articles and workbooks. Keep the sibling code and [two main workbooks](../platelets/methods.md), with the same Python environment. Save [Savage Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC8169801.1/mmc3.xlsx) as external/olinkdelay.xlsx. Use Statistical Model Results, A3:I7526, without its raw tab. Save [Huang Tables S1–S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC8554621.1/mmc1.xlsx) as external/delay2.xlsx. Use Table S2 B5:I76. For the reported Gompertz form, take the final −1 as subtraction, so relative change starts at zero. No individual-level data are exported.

    python -B delay.py data.xlsx sun.xlsx external
    python -B range_check.py data.xlsx sun.xlsx external
    python -B inflammation.py data.xlsx sun.xlsx external

[Time and subgroup comparisons](time.csv) · [Extreme sets](sets.csv) · [Joint targets](joint.csv) · [Envelope counts](envelopes.csv) · [Target bounds](markers.csv) · [Mixture checks](common.csv) · [Inflammation](inflammation.csv) · [Matched names](coverage.csv). The rank columns 0–3 add panel and dilution, then ST25 D, then the remaining controls to the unadjusted correlation. AZ uses exact ARHGEF3 or ZFPM2 sentinels. The additional chromosome 7 control includes rs342293 and rs342298.
