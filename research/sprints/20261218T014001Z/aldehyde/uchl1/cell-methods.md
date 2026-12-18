# Reproducing P59e, f, i and j

**AI-assisted, exploratory · 18 December 2026 UTC** · [Interpretation](cell-results.md) · [Counting audit](methods.md)

Follow [the input and table instructions](methods.md#reproduce) through `bounds.py` and `sn_input.py`. From the same directory, with the same Python environment plus scikit-learn 1.8.0, run the following. Allow several GB of working memory. Graph calculations can take minutes.

```bash
python panels.py inputs cache results --fetch
python reference.py inputs cache results
python confirm.py inputs cache results
```

[panels.py](panels.py) downloads the two external supplements from the public PMC open-data bucket when missing and verifies SHA-256. The file inputs are the six mouse matrices at [GSE305396](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396) and Kuo Supplemental Tables 1–3. No raw expression tables or inferred barcode labels are distributed.

## Study-specific decisions

* [Kuo et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13461168/), Methods, Seurat processing, Fig 1 and supplements. Use features found in at least two barcodes of a library before filtering columns. Use 300–4,000 genes and mitochondrial fraction ≤10% as primary. Eight settings cross 300 or 500 with 5%, 10%, 20% and 100%. Inclusion above 10% is an intentional stress test outside the source protocol. The two queried labels Rn18s and Hprt1 have no matching names here. Hprt is present. A feature removed for an individual sample contributes zero surviving counts in it. Library i=0,1,2 denotes WT 1–3 and i=3,4,5 denotes mutant 1–3.
* [cells.py](cells.py) checks that the first 25 names on each cluster sheet equal those in `Top25ClusterMarkers`. Withhold all `GENES` from [sn_input.py](sn_input.py), the 60 forced directions, structural features, mitochondrial features, the duplicated name Aldoa and unavailable Marchf1. This leaves ≥9 markers per class. The structural rule requires ≥3 of Ttn, Neb, Dmd, Ryr1, Obscn and Myom1 plus ≥10 UMIs across them. Structural and estimated muscle gates overlap, and neither has known accuracy.
* **Expression score.** Log(1 + 10,000 × UMIs / library depth) within a nucleus. Standardize each marker across default nuclei with SD floor 0.2 and clip to ±4. Use the class of greatest mean. **Binary alternative.** For detection use log(inside rate / outside rate) and for nondetection the log ratio of complementary probabilities, from Table 3 pct.1 and pct.2 clipped to 0.005–0.995. Average across markers, then take the greatest score. Scores have no probability interpretation. Apply both fixed rules to other QC populations.
* **Graph.** [neighbors.py](neighbors.py) removes measured targets, primary markers, technical, duplicate, and external mouse panel names. Restrict to genes detected in ≥1% of default nuclei, then select 2,000 with large standardized log variance-to-mean ratios within 20 expression bins. Use log library-normalized counts, SD floor 0.2, scaled upper bound 10, centered principal components and cosine similarity. Predict the most frequent main label of 25 neighbors among the other five mice in 35 components. Also check 15 neighbors in 20 components and 50 in 35. The graph uses raw feature rows on selected nuclei. The denominator still uses the two-barcode filter. The three later human marker counterparts outside the original exclusion list may enter the graph. Feature selection and PCA use all six samples. The neighbors exclude the query mouse, but this remains a same-study comparison.
* **Calibration.** Compare proportions against [P59g](README.md), not unknown single-nucleus truth. Main and binary labels agree on 79.9% of retained nuclei. Spearman correlations across 17 mutant-minus-WT shifts are .993 and .990, respectively, with per-mouse total variation distances .049–.158 and .061–.122. Main and graph agree on 76.0%, and the graph’s shift correlation is .971. Within a mouse, total variation is half the sum of absolute discrepancies in proportions. This comparison is partly circular because reference markers came from this study.

## Detection and normalization

[overlap.py](overlap.py) calculates the direction checks and within-mouse co-detection. For 27 pairs and eight definitions preserve the marginal positives a and b in each stratum of n nuclei. The expected joint count after uniformly permuting one label is ab/n. Sum that over strata. Tabulated fixed-margin variances refer only to the hypothetical shuffle. They do not estimate biological uncertainty. [confirm.py](confirm.py) independently groups the retained observations by five explicit variables and checks the joint counts, expectations and variances for all 162 primary mouse-by-pair cells. The three planned Eda2r partners are Map3k14, Nfkb2 and Relb. Other pairs, especially those motivated by extreme samples, are controls or exploratory.

The primary strata use animal, main myonuclear class, half-log₂ bins of depth and number of genes, and mitochondrial fraction bins ending at 1% and 3%. Recompute depth, number of genes and the fraction after removing the two targets. The initial QC and class labels are fixed. Secondary checks change the class rule, drop MTJ, use thirds of log₂ units, or compare with less adjustment. Sparse strata can make a shuffle uninformative. See the movable counts and conditional variances.

[matched.py](matched.py) separately weights each gene to the same distribution of residual depth, complexity and mitochondrial bins in all six animals. Remove the measured gene from those quantities. Require ≥3 eligible nuclei in every animal in a bin. Target weights across bins are proportional to the smallest of the six counts in each bin. Within a mouse split bin weight equally among its nuclei. Weighted CPM is a ratio of weighted sums of target and total UMIs, scaled by one million. Both the structurally gated comparison and the more stringent non-MTJ muscle comparison are included. Each gene has slightly different weights. In the stringent default non-MTJ analysis the sum of bin minima ranges 789–791. Four comparison genes were prespecified before co-detection. The reference sensitivity followed their observed changes.

[reference.py](reference.py) computes comparable changes for all unique non-mitochondrial symbols using inclusive bins for efficiency. Among genes with nonzero means, exclude the study panel and take the 200 closest in Euclidean distance of log₂(detection + 0.0005) and log₂(CPM + 0.1) in WT. Repeat with the six-mouse mean. Use the same additive constants for these ranking contrasts. For the separate single-reference analysis in [confirm.py](confirm.py), divide a target’s positive weighted CPM by the comparator in each mouse, take arithmetic means by arm and log₂ their ratio without offsets. Matching on WT alone can induce regression to the mean. Pooled matching uses the outcome. These ranks are descriptive. Do not equate any of the comparison genes with stable absolute RNA.

## Junction and repair panels

* [Kim et al., Figs 2 and 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC7732842/), Supplementary Data 3, `41467_2020_20064_MOESM4_ESM.xlsx`. First sheet labels MTJ-A and MTJ-B. Second sheet Fiber repair and Dying fiber. Drop one date encoded as a name for ENSMUSG00000020486. There are 19, 62, 111 and 4 usable names, respectively. The last panel is very sparse.
* [Petrany et al., Fig 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC7733460/), Supplementary Data 2, `41467_2020_20063_MOESM3_ESM.xlsx`, second sheet, 243 usable names. [Karlsen et al.](https://pubmed.ncbi.nlm.nih.gov/36924352/), abstract only, eight protein names mapped by same mouse symbol, seven usable after withholding Ablim1. This last comparison is a proxy across species. Its validation in the source tissue was not independently inspected.
* Exclude target, primary marker and structural names from panel averages. Keep names detected in ≥25 structural nuclei overall. Standardize log-normalized expression within each animal against structural nuclei passing default QC. Limit SD and z-scores as above and average available markers equally. Compare upper 5%, 1% and 0.5% tails using equal total weight per animal, strict exceedance of each weighted empirical quantile. Tied scores can reduce the observed upper fraction. Thresholds are recomputed among retained structural nuclei at each filter while calibration stays fixed.
* For within-animal comparisons remove Col22a1 and all scored panel genes from depth and gene count. Match nearest eligible structural nuclei with replacement in coordinates log₂(depth)/0.5, log₂(genes)/0.35 and asinh(mitochondrial fraction/0.01) within Euclidean distance 1. Repeat with each label set. Other muscle nuclei exclude MTJ and NMJ. The mean log₂ depth and complexity differences for the primary mutant 3 positive vs negative pairs were +.010 and −.008. Comparators may be reused. The comparisons do not turn 47 measured nuclei into 47 animals.
* Limitations include correlated nuclei, label construction from this study, loss of rare classes, quality-dependent RNA capture, background RNA, doublets, potentially altered muscle composition and post hoc choice of panels. Nuclei provide no spatial coordinates. A cluster name supplies a hypothesis about location.

## Output map

| Local files | Purpose |
|---|---|
| `frequency_check.csv`, `graph_frequency.csv` | Comparison with the reconstructed group frequencies |
| `source_check.csv`, `graph_source.csv` | Counts, cell-type estimates, detection and normalized changes |
| `directions_checked.csv`, `contrasts.csv` | Eight quality gates and P59i |
| `co_mouse.csv`, `co_arm.csv` | Pairwise observed vs conditional overlap |
| `coverage.csv`, `mtj_markers.csv`, `mtj_panels.csv`, `upper.csv` | External panels, selection and matching |
| `standard_mouse.csv`, `background.csv`, `references.csv` | Capture adjustment and reference sensitivity |
