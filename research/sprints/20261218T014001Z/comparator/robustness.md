# Can sequencing depth or use of an external control explain X02?

**X03–04 · Mouse RNA reanalysis · 18 December 2026 UTC · AI-assisted and preliminary.** [Original concern](../muscle/M05.md) · [X02 source tables](README.md) · [Predictions recorded before these two challenges](challenge.md)

## X03 · Within-library ratios remove the overall scale

![The nominal saline group overlaps both external controls, while the nominal treated group lies near the study’s own WT.](results/balance.svg)

**03:18 UTC.** Start with genes called totally rescued in [Prakasam et al. Fig. 7 and Supplementary Data 1](https://doi.org/10.1038/s41467-023-36186-9). Of the 284 linked to both external references, 168 have positive counts in all 22 libraries. The published disease contrast has 109 increases and 59 decreases among those 168. Divide each increasing gene by each decreasing gene in the same library. A common scaling factor cancels. For each pair, average its log₂ ratios within each group. A pass requires the nominal untreated disease balance to be above the reference and the nominal treated value to be closer to it. We use the published labels throughout.

* Against the original WT, **6,422 of 6,431 pairs** pass. Using male vehicle and two-month WT separately, 279 and 86 pass. Just **five** pass using both. The expected limits were greater than 75% and less than 25%, respectively.
* At a minimum of five counts per gene per library, 3,228 of 3,230 pass using the original WT and two pass using both external references. Omitting the original WT even from eligibility gives five joint passes among 6,785. Including partial recoveries gives 279 joint passes among 30,772 pairs at the original positive-count requirement.
* **03:26 UTC.** As a post hoc simplification, average all the log ratios within a library into a single score. This equals the difference between two mean log abundances. The nominal untreated disease group lies near both external reference groups. The nominal treated group lies near the original WT. The graph shows library ranges, without assuming the thousands of pairs are independent.

**Interpretation, 6/10 now.** A correction using just one multiplier per library cannot fix this feature. Confidence is high for the arithmetic. Genotype, tissue, severity, processing and gene-specific effects remain unresolved. The paper selected the genes for their behavior in these libraries. The result concerns the interpretation of that selected list. It cannot establish an unbiased genome-wide effect. [Ratios and sensitivity](results/ratios.csv) · [Single score and first pair by ID](results/balance.csv)

## X04 · Does this procedure make most apparent recoveries disappear elsewhere?

**03:18 UTC.** We ignored the published list and used identical criteria to pick changes separately within two experiments. In each case ask whether those changes still look corrective against **both** of the same two external quadriceps groups in [X02](README.md). The second experiment is the 52-week tibialis anterior study in [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), [PMID 42096288](https://pubmed.ncbi.nlm.nih.gov/42096288/), processed file 07587-ZY. Use the explicit sample fields for four WT vehicle, four AR113Q vehicle and four AR113Q ASO. Its generic treatment protocol mentions wild-type mice. We used the sample-specific genotypes and treatment fields, consistent with the series’ named groups.

| Within-experiment comparison | Internally selected | Still corrective in both external checks | If disease-up and disease-down each get 50% weight |
|---|---:|---:|---:|
| GSE193539, 13-week AR100Q labels | 3,937 | 64 (1.6%) | 8.0% |
| GSE305395, 52-week AR113Q | 413 | 271 (65.6%) | 71.1% |

**Selection.** Use the 52,729 shared IDs. With at least 1 mean CPM in any of the three groups, require absolute disease displacement ≥1 on the log₂(mean CPM + 0.5) scale, an opposite treatment change of magnitude ≥0.5 and a remaining distance at most half the initial one. Then, for each external control, require the same initial sign and any reduction in distance. There is no significance filter. These new counts need not coincide with published recoveries. The primary analysis uses each library’s own total and no external outcomes in selection.

**Main objection.** The lists are very different. GSE193539 contributes 230 disease-up and 3,707 disease-down entries. The second contributes 400 and 13. Even within disease-up entries the percentages are 15.2% and 65.3%. The equal-weight column is a post hoc check and the 13-gene denominator is weak. The method can transfer in one expression setting while failing in another. Age, muscle region, genotype, disease burden, intervention and laboratory all vary together.

Across the nine combinations of disease thresholds 0.5, 1, 2 and treatment thresholds 0.25, 0.5, 1, the difference remained at least 51 percentage points, including a secondary normalization by median ratios across all libraries. That secondary version uses external measurements in normalization. The 25-point prediction held. Substituting a tibialis anterior WT reference from GSE166655 alone gave 7.1% vs 82.9% with the main thresholds. [Thresholds and direction](results/cross_study.csv) · [Equal weighting](results/balance_study.csv)

**Interpretation, 5/10 now.** Experimentalists can use this as a check against a procedure that always fails. Confidence is moderate in this interpretation and low in cross-lab comparability. No comparison of treatment efficacy follows from these numbers. **Potential 7/10 for X03–04 together** if a verified sample map and matched controls change the target list. That decision is shared with M05, M06 and X02.

## Replay

From this folder, Python with NumPy, pandas and openpyxl. Both programs read the same [hash-checked inputs](inputs.csv) as X02. The second computes raw within-library ratios directly and tests the algebraically equivalent midpoint rule on X04. All four data files were replayed. Data-level independence is unchanged.

```sh
python3 -B stress.py ../input-cache ../new-results
python3 -B paired.py ../input-cache ../new-results
python3 -B plot.py ../new-results
```
