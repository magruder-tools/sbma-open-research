# A second processing of the same libraries

[Question](counts-plan.md) · [GSE248085](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248085) · [GSE142612](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142612) · [NCBI inputs](independent.tsv)

**The large differences in the SBMA cultures persist with alternative quantification.** All eight Hwang samples and all sixteen Onodera samples match their expected NCBI columns better than any other column, including after removing the gene means. Reprocessing helps verify measurements. It does not create more donors.

## What repeats

| Parental SBMA / corrected cells | Deposited counts | NCBI counts |
|---|---:|---:|
| PRKG1 | 1.46 | 1.47 |
| ARHGEF4 | 0.98 | 1.04 |
| KCNIP4 | 0.89 | 0.92 |
| NRXN3 | 2.22 | 2.29 |
| FAM135B | 0.55 | 0.54 |
| MID1 | 0.51 | 0.51 |
| CALCB | 5.13 | 5.07 |
| MNX1, ISL1 and ISL2 | 4.66 | 4.74 |
| CHAT, SLC18A3 and SLC5A7 | 0.99 | 0.99 |
| Signed human developmental panel, 136 genes | 0.77 | 0.76 |

Ratios here use differences of average logged values and include the one-count offset. See [the model results](refit.md) for negative binomial estimates and uncertainty. All four PRKG1 sample comparisons are positive under both measurements. ARHGEF4 changes direction near unity. The raw means for ARHGEF4 also differ dramatically between quantifications, from 128 and 136.5 to 5,930.5 and 6,093.5. The annotation or counting basis for this discrepancy deserves checking before using ARHGEF4 expression. Avoid treating these two numbers as equivalent molecule counts.

In GSE142612, the NCBI PRKG1 estimates are 1.69× in each fraction and all 12 patient versus control group comparisons per fraction are positive on this scale. The corresponding Onodera measurements give 1.72× and 1.72×. Here we center over all eligible rows of the corresponding file. Restricting the centering set, changing the pseudocount or splitting related control labels changes individual values. FAM135B is very low in SBMA here, in line with the [original authors’ finding](https://doi.org/10.1186/s13041-020-0561-1). These are repeated preparations of the same lines. [All targets](results/ncbi_targets.csv) · [Marker and signed scores](results/ncbi_panels.csv)

## A line-specific difference worth clarifying

The [original screen](counts-plan.md) required all six samples outside a pair to exceed 100 raw counts and the smallest of those six plus one to exceed ten times the pair mean plus one. Ten features pass in corrected SBMA, zero in each other pair. This is an exploratory, deliberately stringent screen. It also uses the SCA1 samples as context and should not be read as an SBMA test.

- Nine of the ten features map unambiguously. In NCBI all nine have both corrected values below all six other samples. Eight pass the identical threshold. TYW3 falls short because its minimum among the other six is 80. The mean for the two corrected libraries is only 0.5.
- The remaining feature, ENSG00000291079, maps by current cross-reference to the same GeneID as a *different* deposited row named SDHAP3. Exclude both rows from the direct comparison. Assigning it a clear replication or failure would be misleading.
- The largest differences include **BCOR** (parental and corrected means 1,691 vs 5 in the author counts, 879.5 vs 2 in NCBI) and **RPS4Y1** (1,808.5 vs 4 and 2,479 vs 3). The near-zero denominator makes the exact fold change highly sensitive to the calculation. See the [BCOR hypothesis](bcor-plan.md). The contributing samples are cultures. We do not know which differences occurred before, during or after their derivation.

[All extreme features by mapping](results/ncbi_extreme_features.csv) · [Unrestricted screen](results/ncbi_extreme_totals.csv) · [Threshold grid](results/ncbi_extremes.csv) · [Ambiguous targets](results/ncbi_missing.csv)

### Why the Y signal is insufficient for a chromosome interpretation

The initial [chromosome question](reconciliation-plan.md) arose because of RPS4Y1. In the first quantification 11 mapped Y-linked protein-coding genes reach median count 10 in the four SBMA libraries. The median parental/corrected ratio is 1.028. After omitting RPS4Y1 the remaining ten have median 1.005 and the ratio of summed normalized counts is 1.012. With NCBI, the corresponding median and summed ratios after omission are 1.018 and 1.040 for 12 genes. The measured coding X genes have median ratios of 1.010 and 1.024. Several extreme genes are autosomal. The broad expression pattern provides little support for simple whole-Y loss. It cannot exclude a focal, mosaic, regulatory or technical effect.

Hwang et al. describe normal karyotyping in iPSCs and show representative images in Supplementary Figure 3C. Expression here is measured later, in differentiated cultures. These are distinct specimens and questions. No chromosome abnormality or damage mechanism can be diagnosed from this pattern. [Per-chromosome evidence with threshold checks](results/ncbi_chromosomes.csv)

## Negative controls and reproduction

Across 13,704 shared coding genes with median at least 10 in both measurements of the Hwang SBMA comparison, Spearman correlation of effects is 0.928. Sign agreement is 12,504 of 13,704. The corresponding correlations in the two Onodera preparations are 0.977 and 0.981. These summaries are sensitive to abundance and annotation. Their denominators exclude ambiguous and unmatched features. [Agreement tables](results/ncbi_agreement.csv)

For the sample check, subtract each row's log mean across all libraries of a study and the per-library median of these deviations. Maximize the sum of correlations for a one-to-one assignment. To find the best alternative, forbid each matched pair in turn and take the highest score. Without any minimum count filter, mean matched correlations are 0.799 and 0.902. At a median of at least ten on both inputs, these rise to 0.920 and 0.973. All 24 best correspondences remain unique at the three tested thresholds. This is a check on file agreement, not an independent validation of the identities in the source study. [Sample order and mapping](results/ncbi_groups.csv)

Use the [refit downloads](refit.md#reproduction) and [earlier human cache](transfer.md). The original Onodera file supplies normalized expression. For the study scale we use logged values plus one with robust centering, compared to median-ratio-normalized NCBI counts plus one, then average logged values for the two same-donor YF labels. Thresholds within each arm use the resulting seven groups. The Hwang comparison uses the [five predeclared scales](related.md). Matching allows the NALF1/FAM155A alias, unique symbols or stable IDs recorded in NCBI human gene information and discards ambiguous or competing assignments. Onodera uses its earlier unique nonnumeric labels. At the time of the search NCBI count-table requests for GSE138053 and GSE140015 at the corresponding GRCh38.p13 URLs returned 404. This does not establish that no reprocessing exists elsewhere.

```sh
python3 ncbi_compare.py NEW NCBI INPUT CACHE HUMAN REPLAY
```

[Code](ncbi_compare.py) · [Reader](counter.py) · [Shared identification and scale checks](related.py)
