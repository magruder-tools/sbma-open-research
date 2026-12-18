# H04g–i | The two hormones do not have to cancel

AI-assisted, preliminary · 18 December 2026, 09:42–09:48 UTC · Published group data from healthy young men · [Survey comparison and earlier paired study](../)

In the US cross-sectional survey, a lower mean testosterone (T) and higher luteinizing hormone (LH) later in the day coincided with a nearly flat mean product. Would following the same men give a similar result? Under the assumptions below, the **mean of each man's end-to-start LH × T ratio was between 0.664 and 0.880** in a separate 8-hour study. The lower and upper limits describe missing covariance in that sample. They are not a confidence interval.

### H04g | Which value is the endpoint?

We first used the [abstract](https://pubmed.ncbi.nlm.nih.gov/37977226/) for T and left the mixed LH summary aside. After reading the main text and before digitization, we predicted at least a 10% fall in the mean within-person product ratio even allowing unknown pairing, conditional on the SD label. We inspected the [Exeter pre-proof](https://figshare.com/articles/journal_contribution/Quantifying_the_variability_in_the_assessment_of_reproductive_hormone_levels_/29806898), lines 139–160, 169–180, 206, 248–260, 545–551, Figure 1A,C on PDF page 29, and the [supplements](https://doi.org/10.6084/m9.figshare.24226303.v1), especially S1–5. [Journal record](https://doi.org/10.1016/j.fertnstert.2023.11.010).

| Elapsed time | Mean LH change ± SD, % | Mean T change ± SD, % | Possible mean within-person product ratio, outer bounds |
|---|---:|---:|---:|
| 7 h 40 min | −17.92 ± 32.19 | −14.87 ± 25.79 | 0.619–0.779 |
| 8 h | −13.46 ± 43.12 | −10.82 ± 25.99 | **0.664–0.880** |

**Correction to our earlier abstract-only reading.** The 14.9% fall in T matches the largest fall at about 7.7 hours, as the Results explicitly say. The plot puts the 8-hour fall closer to 11%. For scale, the approximate 95% t half-width from the 7.7-hour T bar is 10.4 points, close to the abstract interval's 10.65. The paper describes bootstrapping. The assay, protocol and repeated draws could all matter. The paper labels the comparison 09:00 to 17:00 while Methods allow study starts from 08:00 to 10:00. Use elapsed time for this check.

### H04h | Allow any correlation

Let X and Y be the LH and T ratios to each man's baseline. For the same n men and ordinary sample SDs, the mean of XY is exactly

```
mean(X) mean(Y) + (n−1)/n × correlation(X,Y) × SD(X) SD(Y).
```

Set correlation to ±1. At 8 hours and n=26 this gives 0.7718 ± 0.1078. This calculation needs no normality. It does require individual percentage changes, common men and the stated meaning of the bars. A ratio of group mean products would weight by each man's starting product. That is a different quantity. The two separate signed-rank tests do not test the product.

[Stress tests](bounds.csv) give upper limits of 0.884 using population SD and 0.893 or 0.907 allowing every vertical coordinate to be misread independently by 0.5 or 1 PDF point respectively. If the bars represented a conventional 95% t half-width or SEM, the corresponding limits would exceed 1. The legend explicitly says SD.

### H04i | Could mismatched draws change this? Post hoc

Figure 1 and S1 identify a cohort of 26, mean age 24, studied for 8 or 8.5 hours. No per-time joint counts are given in those sources. If only 24–26 contribute to each panel within those 26, [bounds for all nine possibilities](overlap.csv) still put the mean **among the people observed for both** below 0.960, taking the plotted summaries literally. Losing three from each panel can lift the upper bound above 1. Neither check says how unobserved men would change.

For unequal counts use Cauchy–Schwarz. The sum of products over the overlap is bounded by the product of each entire observed vector's Euclidean norm. Divide by the smallest possible overlap. With equal counts the observed pairs can be supplemented by arbitrary matches of the remaining observations. Their products are nonnegative, so the bound on the completed sum also bounds the overlap sum.

A separate consistency check gives a reason to verify the averaging. If every man had all 48 plotted values and only baseline was omitted from average changes, Table 1 implies −0.54 IU/L for LH, as in S3. S2 implies (20.67 − 22.66) × 48/47 = −2.03 nmol/L for T, where S5 prints −2.32. Differences in sampling windows, missing assays or weights could break that equality. S1 says 8.5 hours. We use endpoint bars, never the across-day means, for the main calculation.

**H04g–h 5/10, H04i 3/10.** High confidence in conditional arithmetic, moderate in the graph interpretation and low in transport. Men screened for morning T above 11 nmol/L can regress toward their own means. Selection, meals and study procedures are serious alternatives to a pure clock effect. Trial designers should match collection conditions and save both components. Potential **6/10** if paired SBMA sampling quantifies reclassification by visit protocol. No SBMA effect size follows from this study.

### Rerun

Run `python3 -B serial.py` from this folder with the standard library. To verify the readings use `python3 -B serial.py /path/to/preproof.pdf` with PyMuPDF, tested with 2.2, and the [exact PDF](https://ndownloader.figshare.com/files/56852921). The script checks the file hash, axes, centers, elapsed times and downward caps in A and C. Only group summaries are used.
