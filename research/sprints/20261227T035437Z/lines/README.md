# L1–L4 · What counts as rescue in human muscle cultures?

**27 December 2026 · AI-assisted reanalysis.** [Sangotra et al., Fig. 5g–i and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12664462/#fig5) · [Supplemental Tables 1–2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12664462.1/mmc2.xlsx) · [GSE297069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297069) · [Methods and reproduction](methods.md)

**Keep a control arm exposed to the same drug.** In induced skeletal muscle cells, the reported treatment changes often do move RNA expression toward the untreated control cells. But the control cells themselves can change on exposure. Comparing both exposed groups changes which genes look restored. A comparison of exposed cells alone can also hide an unfavorable change in affected cells. Show all four means and the difference in changes before prioritizing a target.

The drug here is **ARD-1676**, an androgen receptor degrader. This experiment uses two affected lines, two control lines and three libraries per line and condition. It cannot answer whether a therapy helps patients. Its RNA results are separate from the paper's protein and animal results. This is a different intervention from [AJ201](../biopsy/).

## L1 · The right column shows the shift

The paper reports 763 higher and 457 lower RNAs. The workbook confirms both counts. Supplemental Table 2 has 72 rows with both absolute log₂ changes above one and adjusted P values below .05. Let **D** be the SBMA minus control difference under vehicle and **T** the change on treatment in SBMA. In 69 rows T opposes D and |D + T| is smaller than |D|. Three move farther from the starting control baseline.

| Gene | Published D | Published T | D + T |
|---|---:|---:|---:|
| LINC02593 | −1.17 | −1.12 | −2.29 |
| ENSG00000261270 | +1.39 | +1.38 | +2.77 |
| PCDH1 | +2.13 | +1.90 | +4.03 |

The label under the second color column in Fig. 5i reads “SBMA + ARD-1676 vs. CTRL”. A reader could take CTRL to mean unaffected cells. We tested the [forecast](figure-plan.md) by comparing the published color ordering with the two possible values.

| Signed color in the PDF | Signs agreeing | Spearman correlation |
|---|---:|---:|
| Left vs D, positive check | 72/72 | .999 |
| Right vs T, change in affected cells | 72/72 | .993 |
| Right vs D + T, approximate gap to controls on vehicle | 27/72 | −.051 |

The web image gives .992 versus −.052 for the right column. Both encode the same figure. Using deposited counts also favors the treatment shift over either residual. [Colors and sensitivity checks](results/colors.csv) · [Independent calculation from counts](results/color_counts.csv)

The row labels are absent. The spreadsheet order explains both color columns extremely well, including the three exceptions. CTRL may have meant vehicle-treated SBMA in the second label. A definitive reading needs the authors' plotting matrix, row identifiers and definition of CTRL. The sum assumes compatible fitted contrasts. **Do not read the second column as the amount of abnormal expression left.**

## L2 · Which gap closes?

Use the same line-level calculation for all comparisons below. Let C be the treatment change in controls. Halving the gap to controls on vehicle requires |D + T| ≤ |D|/2. Halving the gap between groups on drug requires |D + T − C| ≤ |D|/2. Both are descriptive thresholds on the log₂ scale. The two calculations give **62/72** and **35/72**, respectively. Thirty pass only the first, three only the second, 32 both and seven neither. The estimates from counts differ slightly from the workbook.

![Two definitions of the remaining expression gap in 72 genes](results/gap.svg)

| Example from our count analysis | D | T | C | Remaining gap to controls on vehicle | Remaining gap to controls on drug |
|---|---:|---:|---:|---:|---:|
| C1QTNF2 | +2.19 | −1.30 | −1.16 | +0.88 | +2.04 |
| PCDH1 | +2.36 | +1.31 | +3.55 | +3.67 | +0.12 |
| RASSF2 | +1.36 | −1.46 | −0.77 | −0.10 | +0.67 |

C1QTNF2 moves toward the original control level in affected cells. The control response almost keeps pace. PCDH1 moves farther away, yet the groups converge because the control response is larger. RASSF2 illustrates how a common response and a larger affected response can coexist. [All genes](results/contrasts.csv)

The authors report four genes significantly altered in treated controls. The supplemental workbook lacks the control contrast needed to verify that count. Among the **other 68**, both control lines move in the nominally favorable direction for **36**, including **25** that move at least 1.25-fold in both. This supports both directional [forecasts](forecast.md). These are smaller thresholds than the published differential-expression filter. A shared direction does not prove direct androgen responsiveness. An absence of significance in controls cannot establish disease specificity either.

**The strongest robustness finding concerns the controls.** Delete one of three libraries per line and condition in every possible way. The same 19 of 68 genes retain the favorable direction in both controls across all 6,561 choices, including 11 that retain the 1.25-fold threshold. Three of the 11 have mean raw counts of at least ten in every line and arm, **KHDRBS3, RASSF2 and C1QTNF2**. No gene meets our stricter three-part disease-response screen on every deletion. These are stability checks in the same four lines. [Deletion results](results/deletion_genes.csv)

## L3 · Does the screen travel to different lines?

The [three-part rule](forecast.md) requires both affected lines to start beyond both controls in the disease direction, both to move favorably and more than either control, and at least half closure with both groups exposed. **26 of 72** meet it. This changes to **24–39** across offsets, normalization, averaging and ambiguous mappings. The below-half forecast holds under the primary analysis and fails under some alternatives. Forty-eight genes have at least one line and arm with a mean raw count below ten. Eight of the other 24 meet the rule. [Sensitivity](results/sensitivity.csv)

Selection itself can exaggerate reversal. A high affected baseline inflates D and makes T more negative even from noise alone. We therefore restarted from the full matrix. In each rotation one affected and one control line were used for discovery. The other pair was held out. The [new screen](split-plan.md) uses effect sizes, without any requirement to be on the paper's list.

| Rotation | Selected | Disease direction repeated | Affected shift ≥1.25× | Control shift ≥1.25× | Affected shift exceeds control by ≥1.25×¹ | Joint pass² |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 686 | 329 | 237 | 402 | 125 | 17 |
| 2 | 277 | 169 | 168 | 168 | 93 | 26 |
| 3 | 341 | 242 | 161 | 171 | 134 | 34 |
| 4 | 467 | 163 | 200 | 186 | 149 | 39 |

¹ Difference of direction-adjusted shifts ≥ log₂(1.25). All directions come from the discovery pair.  
² Disease direction repeats, both affected and excess shifts pass, and the absolute exposed group gap is at most half the vehicle gap.

Favorable control changes reach the threshold for **40–61%** of selected genes. Just **2.5–10.0%** meet all the criteria in the held-out pair. Both follow-up forecasts hold. Estimating normalization separately for the training and test pairs changes the median joint rate from 8.9% to 9.0%. **The four rotations overlap.** The five alternative disease allocations give median joint rates from 5.9% to 10.3%. This screen cannot cleanly distinguish the true assignment from other groupings. [Full splits](results/split.csv) · [Summaries](results/split_summary.csv) · [Label changes](results/block_swaps.csv)

## L4 · Why the two recurrent names stay off the shortlist

Of 78,936 matrix rows, 1,339 were selected at least once. Nineteen qualified for discovery in all four rotations. **PLA2G4B and GASK1B-AS1** were the only two also passing all four held-out tests. Neither appeared in either supplemental gene table. Another allocation also gave two recurrent hits. Under the [deletion check](stability-plan.md) the rows recur only 1,110 and 972 times out of 6,561. One omitted library in each group can therefore change both names. [Recurrence](results/recurrence.csv) · [Deletion frequencies](results/recurrent.csv)

There is a second reason to check PLA2G4B. In the [Ensembl release 113 annotation](https://ftp.ensembl.org/pub/release-113/gtf/homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz), **2,948 of 4,724** distinct 151-base exon paths for PLA2G4B are identical in genomic coordinates and strand to possible paths from the JMJD7-PLA2G4B readthrough. The overlap is 2,644/4,744 at 300 bases. These are possible paths, **not measured read fractions**. GASK1B-AS1 has much less overlap with GASK1B, 708/8,901 at 151 bases even ignoring opposite strands.

Adding the assigned readthrough counts to PLA2G4B changes our treatment shift from +1.49 to +0.41 log₂. Adding much more abundant sense-gene counts to GASK1B-AS1 also removes recurrence. Both [predictions](locus-plan.md) hold. Distinct biology can be diluted by such pooling. This does not diagnose an assignment error. Check isoform-specific evidence, strand handling and the expression of each component separately before interpreting either row. [Locus summaries](results/locus_summary.csv) · [Annotation overlap](results/geometry.csv)

**Best next question for the authors.** Can the four condition means, the line structure in the statistical model, the difference of shifts with uncertainty, and the actual Fig. 5i contrasts be provided together? Independent affected and control lines, ideally including genetically matched comparisons, could then distinguish a disease-specific response from a response shared across backgrounds.
