# How the cell-line, tissue and activity checks work

[Interpretation](ancillary.md) · [Initial question](plan.md) · [Source files](sources.tsv) · [Original study](https://doi.org/10.1172/jci.insight.182123)

## The short-repeat comparison

[GSE247374](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247374) contains eight mouse Oli-neu libraries. The article and series titles identify four 17Q controls. The workbook indexed by the article uses AR19Q column prefixes. Page 19 and the Figure S28 caption use 24Q in the enrichment description. Analyze the four shorter-repeat columns in their deposited order versus the four AR97Q columns. No sample pairing, clone identity or independence of passages is assumed. These inconsistencies warrant clarification and do not establish that labels were swapped.

[line_qc.py](line_qc.py) verifies accession and workbook order, IDs, headers, count integrity and TPM values. All 16,798 rows have strictly positive raw counts in all eight samples, so the table likely reflects a selection step. Calculate counts per million among supplied features and log₂(1 + CPM). Retain 16,742 genes with at least ten total reads for the sample diagnostics. Center each gene on its sample mean on that scale. Use a singular value decomposition with deterministic component orientation. The first component accounts for 31% of centered variation and separates groups. The nearest library for each sample by Euclidean distance has the same group. This cannot exclude a batch difference. [Libraries](results/cell_libraries.csv) · [Distances](results/cell_pairs.csv)

[cell_compare.py](cell_compare.py) checks both expression sheets for the five NCBI Gene identifiers. The lookup, recorded in code, includes Fam155a under Nalf1. The NCBI snapshot in the manifest is optional and changes over time. Use the signed log₂ of the magnitude of the deposited signed fold change. Check equality to the supplied statistic times its standard error to within 1e−10. Reproduce the paper’s 11 increases and 86 decreases larger than twofold at nominal P < 0.05. The corresponding values using the supplied BH column are 1 and 37. There are 3,583 missing adjusted values, treated as not passing. These are the provider’s model estimates. Approximate 95% limits are coefficient ± 1.96 times the supplied standard error.

Compare signs also using log₂ ratios of group mean TPM and of mean counts after median-ratio scaling. Take the per-library median log deviation from each gene's mean log count, then exponentiate to get the divisor. Leave out one column per arm in all 16 combinations with these divisors fixed. For the PCR reference check subtract the deposited B2m coefficient from the target coefficient. B2m is +0.019 log₂ units. The two assays do not have documented one-to-one samples. [Thresholds](results/line_thresholds.csv) · [Gene checks](results/cell_selected.csv)

## Model agreement

The primary approximation starts from the authors’ Figure 6A entries with adjusted P < 0.05. Each meets |reported log₂ change| > 0.1. Exclude names stored as dates. Compare each exact symbol match with the sign of its available cell-line coefficient. Let p and q be fractions positive in each source. The expected fraction in agreement with unrelated gene identities is pq + (1−p)(1−q). Kappa is the observed excess divided by one minus the expected value. This is a descriptive reference. It does not assert that genes can be independently permuted. The alternate estimates require a cell-line effect size cutoff, nominal P cutoff or adjusted cutoff. The file includes the published totals and an explicit rule for each reconstruction.

For a constant population, take the 25 shared names selected in all four workbook lists, then in a separate calculation use the 9,293 genes matched in every age with unique nuclear names and at least 50 combined molecules in the two [original oligodendrocyte gates](methods.md) of every age. Compare the equal-nucleus effects to the cell-line estimates by sign and Spearman correlation. Neither comparison uses nuclei as independent animals. [Overlap](results/model_overlap.csv) · [Constant populations and alternatives](results/agreement.csv)

## Activity

[calcium.py](calcium.py) joins Figures 9F and 9G on arm, mouse, cell and process, checks unique records, continuous within-cell numbering, matching values and the printed mouse means. The main measure is the mean across observed processes in each mouse. An alternative first averages within each cell and then gives each cell equal weight in that mouse. The median analysis replaces the mouse mean with a median. For area per event, divide total area by total event count within each mouse. This is neither individual peak amplitude nor a duration-adjusted measure.

Apply equal-variance and Welch two-sided tests to the 5 + 5 means. Also enumerate all 252 assignments of five of the ten mice to one group and count absolute differences in group means at least as extreme. Exchangeable labels are a sensitivity assumption. Enumerate all 25 ways of dropping one animal from each arm. To compare with the caption, consider all removals of one cell contributing a single process in AR-97Q that preserve all ten mice. This is one possible explanation for a count discrepancy.

| Measure | Printed P for mouse means | Workbook pooled variance | Welch | Label enumeration |
|---|---:|---:|---:|---:|
| Events | 0.0219 | 0.0172 | 0.0247 | 0.0159 |
| Total area | 0.0381 | 0.0377 | 0.0624 | 0.0079 |
| Area per event | — | 0.1040 | 0.1040 | 0.1032 |

The original process-level test is a separate comparison. The new calculations are unadjusted sensitivity checks on correlated outcomes. The small sample and high variance of total area matter. Neither the exact author selection nor raw imaging windows can be recovered from these sheets.

## Tissue, cell and culture panels

[ancillary.py](ancillary.py) reads Figures 2, 7 and 9 and Supplementary Figures 6, 16–18, 20–22 and 32. Labels and ages come from the article and supplemental captions. The tab named Fig.2C contains the data for panels D–G. The S18L–M numeric table for the 24Q comparator is absent from the workbook tabs. The 24Q marker comparison in S17 uses **15** weeks for the later group with only two control values. The culture comparison uses Figure 9L–M and S32 for intact neurons with different oligodendrocyte preparations. S32A is labeled mean burst duration on the sheet. The prose refers to burst rate. Exclude the distinct S31 arms with one value per group from claims of replication.

For the small panels take the mean in each group, the difference, and the ratio for positive scales. Enumerate all deletions of one from each group and all allocations of the original group sizes. The latter requires exchangeability, which cannot be established for technical samples or observational groups. Participants and mice can recur across panels. There is no multiplication of nominal evidence across correlated outcomes. No raw human records are redistributed.

## Sharp fluorescence bounds

For each arm of S20C–D and S21C–D, assume the listed n values are the contributions to three nonempty animal groups on the reported scale. For every positive integer triple i ≤ j ≤ k summing to n, the equal-animal mean assigns weights 1/(3i), 1/(3j) and 1/(3k) to i, j and k values respectively. For fixed sizes the rearrangement inequality puts the largest weights on the smallest observations for the minimum, and on the largest for the maximum. Both assignments are feasible. Restrict the triples to k/i ≤ B and take the extrema across all remaining possibilities in each arm. The smallest possible ratio is the lower disease mean divided by the upper control mean. Reverse the extrema for the largest. Search the union of all attainable k/i for the smallest B at which the bounds reach or cross one.

This calculation makes no normality or within-mouse correlation assumption. Grouping is unknown and may be structured. It tests sensitivity of the observed sign to grouping only. A different normalization, unreported measurements or an animal with zero observations would change the problem. [check_bounds.py](check_bounds.py) verifies both extrema against an exhaustive enumeration of all assignments for small examples with three through nine observations.

## Commands

Run the [original pipeline](methods.md) through effects.py. Add the GSE247374 workbook and series matrix to INPUT. Retain the supplied source workbook and annotation. Run from this folder with assertions enabled and the same [packages](requirements.txt).

```sh
python3 line_qc.py INPUT CACHE OUT
python3 cell_compare.py INPUT CACHE OUT
python3 calcium.py INPUT OUT
python3 ancillary.py INPUT OUT
python3 check_bounds.py
```
