# P57k.1 · The UBR4 figure and supplemental RNA table use different samples in one calculation

**AI-assisted independent check · 18 December 2026 UTC · Preliminary.** [P57 background](../README.md) · [Spatial lead](../spatial.md) · [Methods and rerun](methods.md)

**If using this muscle growth study to interpret SBMA, recompute the second RNA comparison from the labeled measurements.** [Hunt et al., 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6697171/) tested two ways of reducing UBR4 in mouse tibialis anterior. This is a useful comparison because both Aldh3a1 and Sln rise in the study, as they do in a mouse ALS model. Neither increase alone establishes loss of nerve supply. This work concerns that adjacent model. There were no SBMA patients in these experiments.

**The discrepancy is specific.** In the [NIH-hosted Table S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6697171.1/NIHMS1536139-supplement-3.xlsx), sheet “Sheet 2 - TA RNAseq”, the second treatment occupies H:J. For every one of **16,318** genes, the reported log₂ fold change and P in M:N match using **G:I** instead. That range reuses the last measurement from treatment one and leaves out J. In contrast, the positions in [Fig 5A, PDF page 31](https://pmc-oa-opendata.s3.amazonaws.com/PMC6697171.1/PMC6697171.1.pdf#page=31) agree with **H:J**. The paper’s observation that very few protein hits also meet the RNA thresholds survives.

## What changes when the groups are realigned?

| Derived quantity | Reproduce M:N using G:I | Use H:J as labeled |
|---|---:|---:|
| Second group RNA flags | 192 | 231 |
| Flagged in both RNA contrasts | 98 | 52 |
| Both flags and same direction | 98 | 47 |
| Pearson correlation of log₂ changes | .700 | .442 |
| Spearman rank correlation | .659 | .371 |
| Aldh3a1 log₂ change, row 2 | +3.560 | +4.265 |
| Aldh3a1 nominal P, row 2 | .00322 | .11385 |
| Sln log₂ change, row 1191 | +2.606 | +2.482 |
| Sln nominal P, row 1191 | .0581 | .1119 |

Each calculation keeps the three control columns B:D. Column K is log₂ of the ratio of arithmetic means for E:G versus B:D. L matches the two-sided unpaired, equal-variance t test on the **untransformed** FPKM values. The rule |log₂ change| > .57 and P < .05 reproduces both sets of workbook flags. These are descriptive reconstructions of the workbook, including a data-inferred cutoff. They are poor grounds for declaring discovery across thousands of genes. The paper mentions log₂(FPKM + 1) and limma. See the different conclusions of those [sensitivity fits](methods.md).

- The first comparison stays at 1,093 flags. Of the former intersection, 39 remain and 59 drop out. Thirteen enter. The recalculated second contrast switches direction on 3,060 rows, including changes near zero. Using a strict 1.5-fold threshold in either direction gives 96 versus 47 double flags.
- [GSE126922](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126922), GSM3618175–83, confirms which columns are NT, siRNA5 and siRNA7. The first arm and second arm each have **three**, with the same three control values displayed for both. The methods describe contralateral controls. The table alone cannot establish the full animal pairing. Counting the two effects as independent overstates replication even after realignment.
- All six Aldh3a1 and all six Sln measurements in the two arms exceed their three corresponding controls. The changed Aldh3a1 P value partly reflects a high value included with H:J. J has global log-expression correlations of .9935 and .9934 with H and I. It is unsafe to discard it just because this gene is variable.
- Twenty-one RNA symbols appear as spreadsheet dates. Each nine-value expression vector matched a unique GEO row. This recovers March1–9, Sept1–11 and Sep15. Inferring the last gene from the date alone could turn it into “Sept15”.

## The figure is important counterevidence

Predicted on inspecting the figure at 16:01, then digitized using the deposit PDF. Among 62 isolated dot-like components in the mRNA panel, **62 were within two pixels** of a point predicted using H:J. Only 13 were that close with G:I. Median nearest distances were .30 versus 4.74 pixels. The two far-right positions are approximately (4.51, 3.64) and (4.25, 3.73), close to the recalculated Igfbp2 and Aldh3a1 values. The largest x using G:I is only 3.56. This tests positions. It cannot identify which significance values were used to size the points.

The **protein panel** offers a positive control. The table shows log₂ ratios of arithmetic mean intensities. All 56 isolated protein components fall within two pixels when the figure is predicted from differences of **mean log₂ intensity**, compared with 30 from the tabulated arithmetic method. Both methods use the stated treatment groups. Fitting two common variance parameters per comparison on one-fifth of the protein rows also reproduces both columns of P values on held-out rows.

We found 60 rows flagged in both protein comparisons, giving 57 distinct nonempty symbols. Of 49 joined to RNA by name, Rrad and Ubr4 also meet both published RNA flags. With the realigned RNA columns, only Ubr4 does. A 1.5-fold protein threshold with P < .05 in each comparison leads to the same two names before and the same one after. The central observation in the text accompanying Fig 5A remains credible.

## A separate uncertainty in Fig 6F

The [primary-data workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC6697171.1/NIHMS1536139-supplement-7.xlsx), tab 6F, displays four numbers per condition. Across nine transcripts the last two values are almost exactly accounted for by rescaling the first two, with common sample factors and a gene-specific offset. They could represent alternate normalizations. Green bar heights and upper error tips agree much better with the means and standard errors calculated from the first two displayed values than from all four. The [caption](https://pmc.ncbi.nlm.nih.gov/articles/PMC6697171/#F6) gives three biological replicates. These measurements alone cannot resolve biological n. Request the replicate and reference-gene map before using this qPCR result as quantitative replication.

**What is unresolved.** The deposit contains numerical values and does not tell us how the ranges were chosen. This analysis cannot establish the authors’ software, underlying sample identities or source of a discrepancy. No correction was evident in the PubMed record, PMC manuscript or Crossref metadata on inspection. The publisher’s separate spreadsheet was inaccessible. These statements apply specifically to the hashed NIH files. A versioned author export with the animal map and code is the smallest useful next check.

**Current impact 5/10** for analysts selecting a comparison signature. High confidence about the archived arithmetic. Substantially lower confidence about biological specificity. The change is consequential for intersecting gene lists and limited for the broader interpretation of this paper. The growth study is a comparator, with no evidence here for manipulating UBR4 in SBMA.

[Young vs old knockout, transfer to SBMA and other conditions, P57k.2–3](transfer.md)
