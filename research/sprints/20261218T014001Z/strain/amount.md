# X12e · How much of a muscle profile would explain the trace?

**18 December 2026 · 06:07–06:16 UTC · AI-assisted, preliminary.** [Prediction and selection history](trace.md) · [Mouse RNA series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) · [Study, Fig. 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig7)

**A profile scaled to about two parts per thousand can account for several of the striking muscle markers in the nominal wild-type group.** Among the other two groups, the saline-labeled group fits the trace far better than the treatment-labeled one. But the apparent ability to identify a particular source largely disappears when the genes that suggested the idea are removed. No sample reassignment follows.

## A prediction that only partly worked

After seeing a narrow band of W/D ratios for several muscle genes, we predicted the D profile would explain W at a scale of 0.001–0.003 and fit better than T. W means the four wild-type labels, D the three saline and T the five treatment labels. We would give up a source-specific interpretation if independent muscle profiles did about as well. We inspected the deposited counts and the external study files in the [X01 manifests](../comparator/inputs.csv), [MN1 study](results/mnsources.tsv) and [tissue atlas](reference.tsv).

| Held-out comparison | D | T | Best of 19 external muscle profiles |
|---|---:|---:|---:|
| 49 genes, hold out each gene | **25.84** | 146.68 | 54.95 |
| 40 genes, remove the previously inspected panel members | **24.36** | 50.60 | 24.63 |
| Same 40, hold out each chromosome | **24.63** | 50.77 | 24.66 |
| Further restrict to 22 genes with no counts in either MN1 control, hold out each gene | 20.19 | 37.96 | **15.96** |

Entries are sums of absolute prediction errors in counts per million (CPM) on the same rows within a comparison. Different rows have different target totals. The best external set is selected separately for each row. For the first it is the WT group of [GSE185977](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185977), whose description has [ambiguities](../muscle/M05.md). For the rest it is the four 52-week ASO-labeled tibialis anterior libraries in [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395). The latter also does better than D in root sum of squared errors on the 40 genes, 10.57 versus 11.04. This is a search among related comparisons, without independent statistical validation. A similar fit in another study shows how little it takes to mimic the profile.

* Among the 40 genes, the fitted D multiplier is **0.001896** by least squares, **0.001731** by least absolute deviations, **0.002391** by the ratio of totals. Restoring all 49 gives 0.001759, 0.001743 and 0.001883. The best nonnegative least-squares fit on D and T means assigns zero weight to T for both sets. Including each D and T library separately yields unstable weights. A particular donor cannot be assigned.
* Each of the four W libraries favors D over T on absolute errors with one gene held out at a time. The direction also persists in all 12 gene selection variants for the W mean. But D alone predicts **0.08** CPM for *Tmem52* when that gene is held out, versus **9.91** observed. Tissue specificity in an atlas and low expression in one culture series cannot ensure specificity in another preparation.
* The 40 genes exclude those used to motivate the fit and those in the original muscle panel. The experiment itself and many of its genes were examined before this question. In particular, earlier searches covered the broad count matrix. These are sensitivity tests on the same material. Neither the expression data nor alternative marker panels isolate a mechanism.

## How to interpret the scale

For one candidate profile, minimize the sum of squared differences between W and a nonnegative multiple of that profile across genes. Fit through zero. The multiplier is a scale on library-relative RNA counts. A cellular fraction would require comparable RNA production, capture and normalization, as well as a verified source. A contaminant with different expression could require a different amount. Similar expression of the genes by W itself would also distort the estimate. Library preparation, tissue type, age, disease state, sequencing platform and shared laboratory conditions favor some comparisons. We made no subtraction from the deposited data.

**Current impact 5/10.** High confidence in the relative fit, low confidence in any mechanism. A small amount of RNA can supply prominent muscle transcripts. Curators should require concordant specimen records or independently handled tissue before validating the WT labels with such genes. A higher-impact claim would require a verified specimen and sequencing map or independent aliquots. This result does not separately increase the impact of [the primary check](README.md).

## Reproduction

Use the [X12 preparation](trace.md) and the cache from [X01](../comparator/). Install SciPy in addition to the X10 requirements. The first program verifies inputs, downloads missing files and refits all profiles. The second uses only the Python standard library to check single-source D and T slopes and both deletion calculations by subtracting sufficient statistics from the full fit.

```sh
python3 -B src/tracemodel.py /path/to/cache /path/to/X01-cache /path/to/scratch /path/to/fit-results
python3 -B src/fitcheck.py /path/to/fit-results
```

Use uniquely mapped symbols in the GSE132040 panel, with the same 0.5 CPM offset as X12. Require ≥10-fold enrichment over every other tissue and mean ≤1 CPM in the two GSE111775 MN1 GFP controls, using each file's total gene counts. Eligible genes must occur in all compared matrices. This expression analysis uses all chromosomes. The 40-gene sensitivity removes any of the eleven classic markers or members of the [previously inspected covered set](results/x12_genes.csv). D, T and W use the deposited raw matrix divided by each full column sum and scaled to one million. The external estimates use the same calculation after the [X01 gene mapping](../comparator/reference.py) within each data source. Means weight libraries equally. In the tables, `ols` minimizes squared residuals with nonnegative coefficients, `lad` minimizes absolute residuals and `sum` matches totals. Columns marked `l2` are Euclidean errors. `sqrt` compares square roots of observed and predicted values by absolute error.

[Panel sizes](results/x12_panels.csv) · [49 genes](results/x12_expression.csv) · [Predictions](results/x12_holdout.csv) · [Full comparisons](results/x12_fit.csv) · [Multipliers](results/x12_scale.csv) · [Analysis](src/tracemodel.py) · [Independent calculation](src/fitcheck.py)
