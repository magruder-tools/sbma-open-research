# Reconstructing the two Hwang expression lists from counts

**31 December 2026** · [Public count deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248085) · [Hwang et al.](https://doi.org/10.1093/nar/gkae310) · [First observation and workbook audit](supplement.md)

[Download the new SBMA estimates](results/new_fit_sbma.csv) · [Companion SCA1 estimates](results/new_fit_sca1.csv) · [Numerical checks](results/refit_diagnostics.csv) · [Interpret the column names](#using-the-files)

**The published totals can be reproduced.** Fitting the deposited counts without using the workbook for estimation recovers 620 and 118 selected rows. Removing rows labeled by stable Ensembl identifiers from the *display* leaves precisely the sets in the two worksheets. These numbers explain the paper-to-table difference of 48 and 11. The reason identifiers were omitted is unknown. A separate mismatch between names and numbers inside the SBMA worksheet remains.

## Two ways of matching the new estimates to the original

| Comparison | SBMA | SCA1 |
|---|---:|---:|
| Selected by the new model | 620 | 118 |
| Higher / lower in corrected cells | 257 / 363 | 47 / 71 |
| Ensembl IDs among selected rows, absent from supplement | 48 | 11 |
| Remaining names in supplement | 572 | 107 |
| Log₂ effects matching by printed name¹ | 236 / 572 | 107 / 107 |
| Log₂ effects matching by four archived counts¹ | 572 / 572 | 107 / 107 |
| Adjusted p-values matching by four archived counts¹ | 572 / 572 | 107 / 107 |

¹ Relative error at most one part per million. After matching by the four counts, **all 3,395 comparisons** across coefficients, standard errors, Wald statistics, raw p-values and adjusted p-values pass. The maximum absolute difference in SBMA log₂ effect is 4.0 × 10⁻¹² or less. This is a stringent reproduction of one compatible computation. It cannot establish the exact authors’ code, the origin of a discrepancy or whether any downstream analysis used the displayed labels.

### Why filtering matters

We first retained all 63,241 rows per four-sample experiment. The totals and signed coefficients matched after using the [independent count crosswalk](supplement.md), but adjusted p-values differed by a nearly constant factor in each experiment. The implied multiple-testing denominators pointed to a different grid for DESeq2 independent filtering. We then removed rows with zero counts in all four samples of each separate comparison. This **post hoc diagnostic** recovered the numerical results above. The default filter left 18,789 SBMA adjusted results instead of 18,753 and 19,823 SCA1 results instead of 19,803. The difference between 620 and 572 has another explanation, the identifier display rule described above.

Keeping only genes with total counts of at least 10 before the fit gives 661 and 125, and omitting independent filtering after removing all-zero rows gives 567 and 110. Changing the independent-filter optimization target from the DESeq2 default of 0.10 to 0.05 yields 620 and 119 in the nonzero fit. All counts on this page use a final adjusted p-value below 0.05 and |log₂ effect| above 0.60. These are sensitivity checks. The exact reproduction is useful for diagnosing the file, without being a universal recommendation on preprocessing. [All choices](results/refit_lists.csv) · [Identifier checks](results/refit_difference.csv)

## What the model adds to the biological interpretation

This table uses **parental SBMA over corrected** for readability. The ratio is two to the negative of the fitted coefficient. Intervals are nominal 95% Wald intervals using the fitted standard error, with no simultaneous coverage guarantee. Adjusted p-values are from the reproduced test across genes. Neither the interval nor the p-value represents uncertainty across independent people.

| RNA | Ratio | Model interval | Adjusted p-value |
|---|---:|---:|---:|
| PRKG1 | 1.48 | 0.93–2.35 | 0.492 |
| ARHGEF4 | 1.00 | 0.62–1.61 | 0.999 |
| NRXN3 | 2.23 | 1.88–2.65 | 2.48 × 10⁻¹⁷ |
| KCNIP4 | 0.90 | 0.71–1.13 | 0.796 |
| MID1 | 0.51 | 0.43–0.59 | 4.32 × 10⁻¹⁶ |
| FAM135B | 0.55 | 0.45–0.65 | 6.74 × 10⁻⁹ |
| CALCB | 5.44 | 2.70–10.97 | 1.08 × 10⁻⁴ |

[Target results](results/refit_targets.csv) retain both directions, uncertainty and alternative processing. The predeclared [PRKG1 comparison](candidate-plan.md) succeeded on direction, with uncertain magnitude. The independently computed NCBI counts from the same libraries give 1.49× (0.87–2.55) and adjusted p = 0.665. This differs slightly from the descriptive [logged-count estimate](related.md). NRXN3 is striking in these cells but has potential developmental confounding. Two samples per group and one parental background cannot separate a repeat-associated effect from a line, culture or differentiation effect. The near absence of BCOR in one group deserves a [separate check](bcor-plan.md). Large ratios from very small denominators deserve particular caution.

## Using the files

The new tables contain **our own model outputs** with one row per selected identifier. Retain `geo_row_id` as text. Its original spelling is essential, including when the label is an Ensembl ID. Gene symbols, other identifiers and annotation histories need reconciliation before joining to a different resource. `mean_normalized_count` is the base mean, `log2_corrected_over_parental` is the coefficient and `se_log2` is its estimated standard error. `p_adjusted` is the DESeq2 adjusted value. `magnitude_rank` orders the full selected set by absolute effect, including the identifier-only rows. It differs from ranking only the published rows. A small adjusted p-value is not evidence that perturbing a given gene is beneficial.

`row_with_name` and `row_with_numbers` point to the physical rows of the workbook, including its header. Empty entries designate a selected identifier absent from that sheet. The two columns were added **after** refitting. Keep these files separate from the original supplement. They are research aids pending independent review, not an official correction.

## Reproduction

Use the [GEO and supplementary file manifests](methods.md) and [NCBI sources](independent.tsv). Python uses the libraries in the [supplement audit](supplement.md). Fitting used R 4.5.0 and Bioconductor DESeq2 1.46.0, with no additional design covariates, a parametric dispersion trend and default two-sided Wald tests. Fit SBMA and SCA1 separately with condition as a two-level factor. All calculations use existing public expression data. The input stage checks the correspondence between each GSM, file, internal column label and run metadata. The R stage takes only count matrices. The last two scripts compare results to the workbook. Local scratch files include expression matrices and are not required to review the aggregate results.

```sh
python3 source.py INPUT
python3 source.py NEW maturation
python3 source.py NCBI independent
python3 supplement.py NEW INPUT REPLAY
python3 counter.py NEW NCBI SCRATCH
Rscript --vanilla refit.R SCRATCH
python3 compare_fit.py INPUT SCRATCH NCBI REPLAY
python3 crosswalk.py INPUT SCRATCH REPLAY
```

[Counter](counter.py) · [R model](refit.R) · [Comparison](compare_fit.py) · [Export and assertions](crosswalk.py) · [DESeq2 methods](https://doi.org/10.1186/s13059-014-0550-8). The NCBI gene information file is a mutable public resource. A changed checksum warrants a separately logged version. This annotation affects the secondary NCBI symbol comparison only. The two original-matrix fits can be reviewed on the GEO labels alone.
