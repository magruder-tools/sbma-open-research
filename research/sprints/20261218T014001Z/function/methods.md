# Fig. 8 · Reproducibility and limitations

**X06–07 · AI-assisted exploratory analysis · 18 December 2026 UTC**  
[Interpretation](README.md) · [Full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/) · [Source data ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/41467_2023_36186_MOESM6_ESM.zip) · [Article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/PMC9902531.1.pdf#page=12)

## Which rows were used

We examined the article, Methods sections on animals and statistical analysis, Fig. 8, the linked [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/41467_2023_36186_MOESM5_ESM.pdf) and [public reviewer exchange](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/41467_2023_36186_MOESM2_ESM.pdf), response on moving the wild-type series into 8A. The paper describes randomization and masking of operators to genotype and injection. Treatment at day 21 preceded all reported weekly measurements. The Results mention a control amiR, and the Methods and workbook name saline. We use the workbook names, without inferring equivalence of control preparations.

In the ZIP's source-data workbook, sheet **FIGURE 8**:

* B4:E155, H4:K154 and O4:R156 give mouse, group, age and outcome for hanging, rotarod and weight. The sequences are misaligned after missing records. Pivot by mouse identifier and week separately in each block. R110 is a text missing value at week 12. Week 13 lacks one treated hanging and rotarod measurement for the same mouse and one saline rotarod observation. Weight is recorded then for all 17. The cause of missing tests is unspecified. No wild-type series was located in these blocks. The reported lack of a wild-type effect and the genotype interaction could not be tested from them.
* I171:I174 vs L171:L174 give oxidative percentages, treated vs saline. The figure uses means ± SEM. The number of counted fibers varies. The workbook's pooled oxidative fractions of 37.50% and 49.03% are close to the animal means.
* C194:K196, C200:K202 and C206:K208 supply qPCR values as available. Column order is not a key linking animals to their behavior.
* In the separate summary-statistics workbook, sheet **FIG 8**, rows 2–10 report the weekly test statistics, 12 the t test and 15–17 the expression ANOVAs.

## What reproduces

[replay.py](replay.py) fits saturated treatment-by-week cell means separately in the mutant arms for each outcome. For a contrast matrix L, the sampling covariance under independent homoscedastic errors is MSE × L diag(1/n) Lᵀ. Marginal arm and week effects weight the cells equally. Test the effect of arm averaged over weeks, adjacent differences of averaged weeks and adjacent changes of the arm difference. Use within-cell residual sum of squares divided by the number of observations minus 18. The [independent implementation](check.py) uses ordinary least squares with sum coding and nested reduced models.

| Effect | Workbook F | Refit F | Interpretation |
|---|---:|---:|---|
| Wire arm | 4.26 | 4.265 | Agreement |
| Wire week | 19.26 | 19.256 | Agreement |
| Wire interaction | 1.93, P=.041 | 1.420, P=.194 | At 8 and 134 df, even 1.93 would give P≈.060 |
| Rotarod arm | 11.037 | 11.037 | Agreement |
| Rotarod week | 33.83, P=.579 | .829, P=.579 | P value agrees, statistic differs |
| Rotarod interaction | 1.352 | 1.352 | Agreement |
| Weight arm, week, interaction | 6.67, 33.83, 1.93 | 9.82, 25.77, .955 | Unresolved |

[Refits](results/pooled.csv). For each printed P value in the figure, invert a t test at P ± .0005 to find the [compatible variance interval](results/caption.csv). The three weight intervals do not intersect. [Digitizing six weight means](results/digitized.csv) uses the original PDF p. 12, embedded raster coordinates, x tick centers 339, 398 and 456, y tick centers 525 and 211 at 10 and 30 g. In a band spanning the relevant marker rows, find rows with more than 72% dark or green pixels in strips 11, 13 and 15 pixels wide. Convert the mean vertical coordinate to grams. The worst disagreement is 0.138 g. This checks signs and approximate magnitude. These readings cannot reconstruct the original test or exclude a different source version.

## Accounting for the search

At 03:43, after reading Fig. 8's caption, we predicted that week-13 hanging would be the strongest result in the raw tests, and that rotarod would weaken across comparisons. We then observed the two motor outcomes. The first weight calculation stopped on the text missing value. At 03:44, after viewing individual weeks, we specified an exploratory scan for a sustained difference and an early-treated-ID check. At 03:47 the pooled and per-age results were available. At 03:57 the first scans were run. At 03:59 we added rank, block and omission checks. The timing split, families and labels are exploratory. The figure check followed at 04:02–04:04.

1. **One week at a time.** Compare absolute mean differences to all treatment allocations among observed animals, including ties. Check integer-scaled sums independently. Use Holm for all 27 comparisons across three outcomes and nine weeks. Conditional on observed week-specific samples, each animal contributes once. Repeated use across tests does not invalidate Holm. Post-treatment missingness can break exchangeability. The [week-13 imputations](results/sensitivity.csv) cover endpoints of the test ranges.
2. **Repeated measures.** Permute the same eight treated labels among 17 complete mouse trajectories, 24,310 possibilities, preserving cross-outcome dependence. Compare mean arm differences within every contiguous window of retained weeks, plus later minus earlier differences at all possible splits. Remove any week with incomplete ascertainment for the given outcome in the first scan, which retains eight weeks per outcome. For weight this definition bridges week 12. A second scan retains all nine and carries missing cells with the mouse, averaging available readings within arm and week before averaging weeks. These tests address different hypotheses from an arm main effect. [Complete weeks, 129 entries](results/scan_complete.csv) · [All weeks, 159 entries](results/scan.csv).
3. **Simultaneous tail.** For each candidate, center by the permutation mean, divide by its permutation SD and take the absolute value. Use zero for constant scores. For each allocation find the largest value across the search. Report the fraction reaching the observed candidate statistic. This is a randomization test of the joint sharp null with exchangeable assignment, not a confidence interval adjusted for selecting the best window. For the all-week analysis, each mouse's observation process must be unaffected too.
4. **Expanded family.** Include both data-completeness choices, raw and weekly rank scores and, for complete weeks, ranks of the animal-level summary. That gives 159 × 2 + 129 × 3 = **705 entries**, some repeated or constant. Compute the same joint maximum. The [results](results/broad.csv) address the specified set of choices only. This is a sensitivity analysis covering several analyst decisions, with no adjustment for the entire paper or this research program.
5. **Other sensitivities.** Remove any one mouse, the first four treated in numeric order or [one early and one late week](results/omit_sessions.csv). Numeric ordering gives seven runs of assignment, one-sided P=.157 for at most that many in the absence of restrictions. As a stress test, condition on treated counts in adjacent ID groups of sizes 2–8 with every possible offset, allowing shorter edge groups. Center at the resulting allocation mean. The blocks have no verified biological meaning. Neither a large nor a small conditional tail validates a design. Obtaining the source assignment unit and testing schedule would resolve more than further permutations.

The Fig. 8B/C Holm family is a separate, post hoc four-comparison sensitivity analysis. PCR markers may have been selected in light of earlier results. No causal mediation is tested.

## Replay

Use Python 3.12 with NumPy, pandas, SciPy, openpyxl, PyMuPDF, Pillow and Matplotlib. Save the two files above locally without unzipping. SHA-256 checks are in the programs. Run from this directory with assertions enabled.

```
python -B replay.py source.zip new
python -B check.py source.zip new > new/checks.txt
python -B figure.py article.pdf new
```

Check numerical results against [saved outputs](results/). All study calculations reproduced on a fresh run. Exact permutation tails for four key contrasts agreed with integer sums. Rendering and low-order floating-point digits may vary by software version. [Figure program](figure.py) · [Verification output](results/checks.txt). No source workbook or panel images are distributed.
