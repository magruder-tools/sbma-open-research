# A gene-name mismatch changes which SBMA effects look largest

[Short example and one-command check](../guide/table.md) · [Standalone Python script](verify_table.py) · [Current guide](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)

**Evidence for a possible correction to Supplementary Table 1.** Hwang et al., [Nucleic Acids Research, 2024](https://doi.org/10.1093/nar/gkae310) · [PMC article](https://pmc.ncbi.nlm.nih.gov/articles/PMC11162781/) · [GSE248085](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248085) · [Audit plan](reconciliation-plan.md)

**Before reusing a magnitude, standard error or adjusted p-value, check the gene against the archived counts.** In the version of the supplement distributed with PMC11162781.1, the four numeric sample values in every row can be traced to a single archived gene. All 236 positive rows in the SBMA sheet agree with the name printed beside them. **None of the 336 negative rows agrees.** The same 336 gene names appear elsewhere in that block. In the SCA1 sheet, all 107 match.

The membership and direction of entire blocks survive. Quantitative rankings do not. Of the 10, 20 and 50 largest absolute log₂ effects across the 572 SBMA rows, respectively **0, 2 and 7** genes retain a place in that selection under count matching. The ten most significant negative rows by adjusted p-value also have zero overlap by name. This is consequential for anyone prioritizing targets or building a quantitative signature. It does not by itself invalidate analyses based only on the complete unranked set. The authors’ original analysis files and the timing and source of the mismatch are unknown.

**Update from a separate DESeq2 fit.** The [new analysis](refit.md) recovers all 620 and 118 selected genes and reproduces all 679 published numeric rows after matching by counts. The gene-list length differences are fully accounted for by 48 and 11 identifiers beginning with ENSG. [New SBMA estimates](results/new_fit_sbma.csv) · [New SCA1 estimates](results/new_fit_sca1.csv)

## What the numbers establish

The column convention in this section is **corrected versus parental**. A negative number indicates lower RNA in corrected cells. [Our prediction checks](related.md) use the opposite ratio. Row numbers count the spreadsheet header as row 1.

| Gene | Row with that name | Log₂ effect beside it | Row whose four numbers match the gene | Log₂ effect there |
|---|---:|---:|---:|---:|
| FAM135B | 133 | +0.875 | 133 | +0.875 |
| VEGFA | 206 | +0.677 | 206 | +0.677 |
| NRXN3 | 275 | −0.698 | 416 | −1.156 |
| MNX1 | 331 | −0.840 | 473 | −1.438 |
| ISL1 | 363 | −0.956 | 507 | −1.764 |
| CALCB | 390 | −1.028 | 534 | −2.444 |
| ISL2 | 404 | −1.092 | 548 | −3.393 |
| CAT | 421 | −1.164 | 566 | −8.353 |
| BCOR | 423 | −1.175 | 568 | −8.478 |
| RPS4Y1 | 426 | −1.179 | 571 | −8.898 |
| LYNX1 | 428 | −1.182 | 573 | −10.701 |

The four numbers beside CALCB match BMPER exactly after reversing normalization. CALCB's archived observations match the numbers beside MAFA. The adjusted p-value beside NRXN3 is 0.0416. The matched numeric row has 2.48 × 10⁻¹⁷. These are values from the table under two possible conventions, **not** newly estimated p-values. PRKG1 and ARHGEF4 are absent from the listed genes. The PRKG1 finding comes from a separate prediction and the full archived matrix.

- [Machine-readable crosswalk](results/supplement_rows.csv). For a row containing numbers, find the candidate printed name in the indicated row of the same worksheet. This is one-to-one. Do not shift an entire block by a constant.
- [Specific targets, both interpretations](results/supplement_targets.csv) · [Top lists](results/supplement_priority.csv) · [All diagnostics](results/supplement_summary.csv)

## How to check without trusting the names

1. Open only the two expression tables in the [public supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC11162781.1/gkae310_supplemental_files.zip). Compare the read-only spreadsheet reader with the underlying XML cell addresses, strings, values and visibility. No formulas in either sheet. The [source manifest](sources.tsv) identifies the exact file and hash. This finding is version specific.
2. In the [GEO count files](maturation.tsv), select the four columns named by each table. For each row positive in all four samples, subtract the mean of its four natural log counts from each log count. Exponentiate the column medians to recover four size factors. Use all 25,242 eligible SBMA rows and 24,398 SCA1 rows. This step does not read the gene names in the supplement.
3. Multiply the four reported values by their respective size factors. Every value is within 5.3 × 10⁻¹¹ of a whole count. Require a **unique** match of each full four-number vector among all 63,241 deposited rows. All 679 vectors pass. Only then compare gene names. Repeating the check using the ratio of the sums separately in each block recovers the same factors and assignments. [Factors](results/supplement_factors.csv)
4. Check all 24 permutations of each sheet’s columns. With factors kept with their columns, the next best candidate identifies only 12 of 572 SBMA rows and 3 of 107 SCA1 rows. Moving only the values does worse. [Column controls](results/supplement_columns.csv)
5. In the 336 negative rows, Spearman correlation between printed log₂ effect and a simple archived log₂ ratio with a one-count offset is **−0.435** using the printed names and **+0.99991** using the matched names. With no offset, 332 of 332 finite ratios agree within 0.05 log₂ units. Four involve a zero group mean. The printed statistics equal coefficient divided by standard error to within 1.2 × 10⁻¹³ across the SBMA rows. The printed two-sided p-values agree with those statistics to relative error below 7 × 10⁻¹³. Internal consistency alone would miss the problem.

The article reports 620 and 118 differences. These versions of the tables list 572 and 107 unique genes. Every listed entry has adjusted p < 0.05 and absolute log₂ effect > 0.60. The row reassignment does not explain the difference in totals. The subsequent [model check](refit.md) accounts for the totals while leaving the authors’ display choices unverified.

## What to request

The smallest useful check is an original, identifier-keyed result export with the exact contrast and filtering criteria. Compare CALCB at rows 390 and 534, NRXN3 at 275 and 416, and the total list lengths. Check the source table used for any ranked figures separately. The archived counts could also carry label errors. This reconstruction establishes a discrepancy between public files, with no attribution of intent or claim that the manuscript’s biological conclusions all change. It is an audit for verification. No one has been contacted.

## Reproduction

After [downloading the indicated inputs](related.md#reproduction), run the following command with Python, NumPy, SciPy, pandas and openpyxl. The script reads the original without changing it. It emits six tables of comparisons and row indices. The scale used here is the unrescaled median of log ratios needed to reconstruct the deposited values, distinct from the slightly rescaled descriptive ratios in the separate prediction analysis.

```sh
python3 supplement.py NEW INPUT REPLAY
```

[Code](supplement.py) · [Follow-up on separate processing of these libraries](counts-plan.md) · [A potential cell-line difference](bcor-plan.md)
