# What the three different comparisons in Supplementary Fig. 10 support

[Hirunagi et al., 2026](https://doi.org/10.1038/s41467-026-70244-2) · [Supplementary information, PDF page 13](https://pmc-oa-opendata.s3.amazonaws.com/PMC13031292.1/41467_2026_70244_MOESM1_ESM.pdf#page=13) · [Source Data workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13031292.1/41467_2026_70244_MOESM4_ESM.xlsx) · [Analysis plan](t01-plan.md)

**A distinction that matters for secondary use** is the comparison between a treated mutant and wild type versus the effect of exposure *within* mutant mice. The figure reports two small adjusted p-values for the first comparison. We can reproduce both. The corresponding within-mutant contrasts point down but are less precise. A separate issue affects the deposited wild-type control data. These are checks of a neonatal molecular finding. They cannot settle the other phenotypes in this paper.

## 10d · The heatmap numbers identify the study

The workbook tab **Suppl. Fig. 10** describes testosterone in L4 but says **AR-ASO** in O6. A numerical comparison resolves what the numbers in that column represent. For each gene, divide the arithmetic mean TPM in each arm by the arithmetic mean in WT. All three groups have three animals.

| Source and contrast | Matching values out of 13, rounded to eight decimals | Largest absolute error |
|---|---:|---:|
| GSE286003, 97Q / WT versus column N | 13 | 4.02 × 10⁻⁹ or less |
| GSE286003, testosterone-treated 97Q / WT versus O | 13 | 5.00 × 10⁻⁹ or less |
| GSE261519, 97Q / WT versus N | 0 | 0.196 |
| GSE261519, AR-ASO 97Q / WT versus O | 0 | 0.760 |

Rows 7–18 use the printed symbols. L19 says **Thrsb**, the figure says *Thrb* and only Thrb appears in the deposited expression matrices. Substituting the figure label reproduces both numerical entries. The plot label and caption for the third arm are supported. A downstream analysis reading only O6 could reverse the intervention interpretation. [Alignment](results/fig10_ratios.csv) · [Other scales](results/fig10_match.csv) · [GSE286003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286003)

## 10e · The p-values refer to wild type

We used the workbook’s B2m-normalized PCR values, **three observations per group**, applying one-way ANOVA and Tukey comparisons on the deposited scale, as described in the caption. The ratios are arithmetic means. The simultaneous intervals are for mean differences on the PCR scale, not for ratios.

| Gene | Treated 97Q / WT | Tukey p | Treated 97Q / 97Q | Tukey p | 95% simultaneous interval for treated 97Q − 97Q |
|---|---:|---:|---:|---:|---:|
| Kcng4 | 0.319 | 0.0955 | 0.615 | 0.745 | −2.422 to 1.472 |
| Rab37 | 0.355 | **0.0179** | 0.472 | 0.112 | −1.076 to 0.126 |
| Tmod1 | 0.353 | **0.0218** | 0.502 | 0.184 | −2.439 to 0.492 |

The figure’s brackets connect WT and the treated 97Q group. The caption and text are consistent with that comparison. All three within-genotype ratios are also below one, including sizable differences for Rab37 and Tmod1. The small sample sizes leave substantial uncertainty. Tukey correction here is among three groups for **one gene at a time**. Selection from RNA-seq hits and testing several genes add uncertainty. The data do not demonstrate equivalence between the two mutant arms. [Full tests](results/fig10_tests.csv)

## 10f · One wild-type triplet warrants verification

The three values in W23:W25 (Rab37) are exactly repeated in Z23:Z25 (Tmod1), including all available decimal places. The plotted treated WT Tmod1 points look different. We checked the 45 dots in all 15 PCR groups against the native 2,916 by 3,290 pixel raster in the supplementary PDF. The grouping and axes were read manually. We sorted the three numbers within each group to avoid assuming a mouse order.

- The other 14 groups, including treated WT Rab37 and the vehicle WT Tmod1 group, agree within **1.30 pixels** for all 42 points.
- For treated WT Tmod1, all three differ by over two pixels and the largest residual is **24.20 pixels**. Allowing another two pixels for a point center and one for the axis calibration still leaves over 21 pixels. The plotted range is about 0.485–0.998 versus 0.591–0.977 in those cells.
- The mean from the plot is about 0.721, near the workbook mean of 0.730. The main issue is recovery of the **individual values and dispersion**. The plot is insufficient for replacing the values. A repeated number in two other individual cells, T9 and Z9, is visible in both plots and alone would not support the same inference.

The 10f t-test results in the [table](results/fig10_tests.csv) describe the file as retrieved. A direct treatment-by-genotype claim requires compatible treated and comparison arms and a formal interaction. Separate tests, one in each genotype, do not establish specificity. We did not combine PCR and RNA-seq replicates or assume that individual mice matched across assays.

[Point audit](results/fig10_points.csv) · [Code with all coordinates](fig10.py) · [Original source hashes](../glia/sources.tsv) · [PDF hash](maturation.tsv)

## A focused check for investigators

Could the authors confirm the intended O6 header and L19 symbol, and check which three Tmod1 values underlie the treated wild-type points in 10f? A corrected or versioned table would help subsequent studies use the correct intervention and compare dispersion. Separate confirmation of the sex and assignment of the RNA-seq replicates would clarify a [sample-level observation](t01-plan.md). None of these observations implies a cause for the discrepancy.

## Reproduction

Use the GSE261519 and GSE286003 files, workbook and supplementary PDF listed above. Run from this directory with PyMuPDF 1.26.6, openpyxl, NumPy, pandas and SciPy as described in [methods](methods.md).

```sh
python3 fig10.py /path/to/glia /path/to/maturation results
```

The tests compare the retrieved files. Raw PCR amplification traces and a verified cross-assay animal key were unavailable. No figure images are redistributed.
