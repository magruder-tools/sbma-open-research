# Replaying P57k.1

[Finding and scope](README.md) · [Python audit](audit.py) · [Figure checks](figure.py) · [Independent R audit](recheck.R)

Run from this directory. The first command downloads five public inputs and validates SHA-256. You may omit `--fetch` when all five files already exist in the input directory. If a deposit changes, preserve the old files separately and compare the versions before changing any digest.

```bash
python audit.py inputs results --fetch
Rscript recheck.R inputs results
```

Tested in Python 3.12 with NumPy 2.5.5, pandas 2.2.3, SciPy 1.17.0, openpyxl and PyMuPDF. R 4.5.0 with readxl 1.4.5 and limma 3.62.2. Output includes an RNA comparison table with the as-displayed and label-aligned results, plus checks for sample matches, date cells, triplet comparisons, protein P values and figure agreement. Retain raw inputs locally. No third-party spreadsheets, count matrices or images are included.

## Restoring sample labels

The GEO series description and individual sample titles specify three non-targeting controls, three siRNA5 and three siRNA7 libraries. The GEO columns match the order of those titles. Across 16,318 rows and nine values per row, using absolute plus relative tolerances of 2×10⁻⁶, every corresponding column matches completely. No non-corresponding column pair has more than five matching rows. For 21 date-formatted symbols we matched the entire nine-value vector to a **unique** row of the full 23,231-row GEO file. This recovers the identifiers by numerical linkage independently of the displayed dates.

## Arithmetic and multiple testing

In [Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6697171.1/NIHMS1536139-supplement-3.xlsx), sheet 2, form all 84 triplets of B:J against fixed B:D. Triplets overlapping B:D are just numerical checks. Compute the log₂ ratio of means and the two-sided pooled-variance Student test with 4 residual degrees of freedom. At absolute tolerance 10⁻⁹ only E:G reproduces K:L and only G:I reproduces M:N. R reads the workbook separately and checks the algebra with direct t tests on spaced rows. The .57 threshold was inferred after examining flags. Changing it to .5699 or .5707 has no effect on the two intersections.

The [methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6697171/) mention log₂(FPKM + 1), limma and false discovery rate. We used the groups as labeled, all 16,318 displayed rows, one three-group design and two contrasts against the shared control. Benjamini–Hochberg (BH) adjustments are per contrast. The primary log analysis uses empirical Bayes moderation. A second fit allows a mean–variance trend. No within-animal correlation was modeled because individual pairing cannot be recovered. Other filters, count-based models or an animal map could matter.

| Analysis | First / second RNA genes at BH < .05 | Aldh3a1 adjusted P | Sln adjusted P |
|---|---:|---:|---:|
| Raw FPKM Student | 6 / 0 | .148 / .717 | .282 / .712 |
| Log expression limma | 420 / 1 | .0455 / .216 | .0596 / .333 |
| Log expression limma with trend | 18 / 5 | .0559 / .190 | .0649 / .424 |

The number of discoveries is highly model-dependent. Both moderated analyses recover Ubr4 itself in both groups. These sensitivity fits do not establish which internal analysis produced the manuscript.

## Protein controls

Sheet 1 has four controls F:I and two triplets J:L and M:O. The headings in J and K repeat the same replicate number. We use positions and cannot resolve that identifier. Both log-fold columns reproduce using the ratio of arithmetic means. For Q and S, denote the difference in mean log₂ intensity by d and the sum of the two groups’ within-group sums of squares on that scale by S. Form

```text
t = d / sqrt((1/4 + 1/3) (S + v u) / (5 + v))
df = 5 + v
```

Fit positive v and u by least squares of log P differences on zero-based rows with index modulo 5 equal to 1. The estimated pairs are (3.01573, .011286) and (3.12612, .017946). On the remaining 4,737 rows per group all P errors are below 3×10⁻¹³. This reverse calculation supports a consistent moderated test. It does not identify the original normalization or software.

Protein flags still need clarification. The two Rtn4 rows (Excel 304–305) carry second-arm flags at P=.227 and .359. Using the workbook’s flags gives 60 dual protein hits. Applying |fold change| on the log₂ scale > log₂(1.5) and P < .05 independently gives 56 using arithmetic or geometric means. Either rule leaves just Ubr4 in the aligned dual RNA intersection after exact symbol matching. Missing symbols and alternate identifiers limit the overlap.

## Figure coordinates

The [NIH PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC6697171.1/PMC6697171.1.pdf) contains raster figures. On p. 31, choose axis bounds from grid lines, mask the Ubr4 text, threshold RGB mean at 200, 216 and 230, take eight-connected components ≥3 pixels and ≤6 pixels along either dimension, and compute darkness-weighted centers. Match each to the nearest predicted point in pixels. The middle cutoff gives 62 components in the RNA plot. With each cutoff H:J ranked first of all 20 triplets of the six treatment columns by agreement within one pixel. At the middle cutoff the best triplet placed 57 within one pixel, the next best 8. This consistency check tolerates overlap and ignores the crowded center. It is exploratory, uses a manually read grid and cannot recover labels or dot sizes.

On p. 33, the visibly distinct green bars were chosen for the qPCR check. We compared estimates from every subset of two to four displayed siUBR4 values F:I. Use 85 pixels per unit. Three color-width cutoffs all select F:G. The estimated heights match the F:G mean within .013 units, the top tips match the mean plus one standard error within .008. If we compare the log₂ values in each condition’s second pair to the first pair, the differences can be written as a gene offset plus a shared column offset within .000006. The additional values contain very little new cross-gene variation. We cannot infer how the biological replicates were combined or how significance markers were assigned.
