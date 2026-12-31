# Nine possible control pairs in two SBMA mouse RNA deposits

[Hirunagi et al.](https://doi.org/10.1038/s41467-026-70244-2) · [GSE261519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261519) (A) · [GSE286003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286003) (B) · [Pairing plan](overlap-plan.md) · [Sensitivity plan](dependence-plan.md)

**Recommendation for reanalysis.** Treat the day-seven WT, untreated 97Q and scramble control groups in these two deposits as potentially paired until sample provenance is clear. Every one of nine sample numbers selects the corresponding number in the other file by similarity of deviations from the group mean. This affects our initial interpretation of [the two genotype profiles](axis.md) as evidence of transfer between sets of mice.

The data are compatible with two libraries from a tissue source, correlated litter, sampling or processing effects, or a common rule for numbering samples. They do not identify which explanation is correct. The investigators report three animals per group in individual experiments. These checks address a secondary analysis that combines experiments.

![Nine within-group sample matches across the two GEO accessions and sensitivity of four comparisons to excluding pairwise products](results/paired.svg)

## Four changes in interpretation

1. The 97Q minus WT expression difference still points in the same direction in **all 36 splits** that keep potentially matched observations apart. The agreement weakens appreciably. Each split uses very few mice, and they reuse the same data.
2. Across 14,713 genes, AR-ASO minus untreated 97Q points against the genotype difference in **six of six splits**. The additional effect of testosterone relative to untreated 97Q has **two positive and four negative** splits and is close to zero on average along this direction. This comparison describes transcription, without estimating benefit.
3. Agreement between the two REST-related contrasts is especially sensitive. The mean dot product per gene falls from 0.00985 to 0.00360, a **63% reduction** under the pairing assumption. Five of six splits stay positive. The contribution from the 77 myelin references changes from +0.05285 to −0.00034 per gene. This makes a shared broad response a less compelling starting point for follow-up.
4. The paper’s 13 selected maturation genes remain interesting for the testosterone comparison. The corresponding product with the genotype reference is +0.0412 before and +0.0494 after removal of the matched contributions, positive in five of six splits. For the two REST comparisons against one another, the same panel changes from +0.0346 to −0.0492, positive in just two of six. This second use of the 13 genes was exploratory. The paper focuses on a different set of [REST-related targets](rest-specific-plan.md).

### Sensitivity to short genes and abundance

| Reference and target | Full projection | Exclude matches | Exclude matches and restrict to longer coding genes | Autosomes with positive adjusted product |
|---|---:|---:|---:|---:|
| A genotype vs B genotype | +0.578 | +0.368 | +0.482 | 19 / 19 |
| A genotype vs B additional testosterone | −0.084 | +0.011 | −0.010 | 11 / 19 |
| B genotype vs A AR-ASO effect | −0.361 | −0.262 | −0.336 | 0 / 19 |
| A Rest4-ASO effect vs B Rest-ASO3 effect | +0.225 | +0.082 | +0.095 | 16 / 19 |

The second numerical column removes same-number cross-products and retains the original denominator. The third repeats that operation with its own denominator on 13,011 protein-coding symbols with at least 1,000 bases in the M23 gene-sums length field. Chromosomes are partitions of the same mice. Alternate centering matters. Without removing the typical shift, the additional testosterone projection after excluding matches is −0.141. It should not be assigned a confident sign.

[All transformations](results/disjoint_whole.csv) · [Gene panels](results/disjoint_panels.csv) · [Every split for selected comparisons](results/disjoint_splits.csv) · [Chromosome sensitivity](results/disjoint_chromosome.csv)

## Why consider pairing?

The [run records](results/cord_runs.csv) establish different library identifiers and sequencing instruments. The WT and 97Q samples were submitted in March 2024 in A and January 2025 in B. The scramble samples were submitted in March 2024 in A and August 2025 in B. The GEO files describe independently prepared libraries. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC13031292.1/41467_2026_70244_MOESM2_ESM.pdf) describes biological replicates. The [review correspondence](https://pmc-oa-opendata.s3.amazonaws.com/PMC13031292.1/41467_2026_70244_MOESM3_ESM.pdf) discusses additional sequencing during revision on pages 11, 19 and 20. The authors’ [public code](https://github.com/waterriding-design/Hirunagi-et-al.-2025) concerns a separate single-nucleus comparison. We found no cross-deposit animal key.

For each of the 14 arms of three, subtract each gene's mean within that arm from the centered log₂(TPM + 0.5) values. That removes the difference between groups. Compare the resulting individual patterns using cosine. Within each candidate pair of groups, choose the best one-to-one match out of six possibilities.

| Group in A and B | A accessions, in order | B accessions, in order | Same number | Other numbers |
|---|---|---|---:|---:|
| WT | GSM8146063–65 | GSM8714717–19 | +0.361 | −0.179 |
| 97Q untreated | GSM8146066–68 | GSM8714720–22 | +0.284 | −0.139 |
| Scramble | GSM8146078–80 | GSM9197420–22 | +0.432 | −0.213 |

The first two groups were the explicit prediction, prompted by Erdr1 and an earlier across-study distance check. The last emerged in the wider comparison. They give the **three largest optimally assigned averages of 91 group pairs**. The fourth highest is +0.168. The two active REST-related groups have −0.059 by same number and +0.072 even after optimizing the assignment. Removing a group mean constrains the unmatched average to be negative when the diagonal is positive. The independent information lies in the pairing and the size of the match. The nine diagonals are all row and column maxima by cosine. Other metrics have exceptions, including five of six mutual matches in WT and 97Q by Spearman correlation. Under the original gene filter, only 11 of 19 autosomes select the number-preserving assignment as unique best in both genotype groups together.

Two exploratory checks add context. Removing all 16 directions of within-arm expression variation estimated from the **other 24 libraries** preserves all nine mutual best matches. Average matched cosines are +0.321, +0.224 and +0.375 in table order. This leaves room for sample-order effects and other structured variation. For a separate diagnostic, ask which sample is highest or lowest when the gap to the next closest value is at least 1.5-fold in both files. The extreme number agrees on 86/132 WT, 131/188 untreated 97Q and 142/180 scramble gene-direction comparisons. Other active arms show 28/117 for AR-ASO vs testosterone and 23/80 for the two REST-related arms. The genes are correlated and some enter both directions. None of these counts are independent replicates or valid tests of sample identity.

[All arms](results/mouse_pair_arm_pairs.csv) · [Individual pairs](results/mouse_pair_all_individual.csv) · [Assignments](results/mouse_pair_both.csv) · [Other expression directions](results/pair_modes.csv) · [Extremes](results/pair_outliers.csv) · [Contributors and misses](results/pair_extremes.csv)

## A negative control from 7.2 million read pairs

Using the [same three windows as the marker screen](read-methods.md), count exact 202-base fragment strings in common between samples. Use each distinct string once. For the second column of results, keep only strings observed in precisely those two libraries in the set of twelve. The counts are medians over the indicated number of two-library comparisons.

| Comparisons across files | Pairs of libraries | All shared strings | Shared by those two only |
|---|---:|---:|---:|
| Same genotype and number | 6 | 2,327.5 | 592.5 |
| Same genotype, different number | 12 | 2,337.5 | 580 |
| Different genotype | 18 | 2,217 | 545.5 |
| Scramble, same number | 3 | 2,232 | 563 |
| Scramble, different number | 6 | 2,149 | 525 |
| Active REST-related arms, same number | 3 | 3,049 | 753 |
| Active REST-related arms, different number | 6 | 3,131.5 | 755.5 |

The first three rows use the twelve WT and untreated 97Q runs. The last four use a second set of twelve runs. There is no clear excess of shared strings for the expression matches. Each sample contributes about 1% of available reads, from nonrandom positions. Repeated fragments arise even across unrelated libraries. This evidence does not support simple file duplication. Independent libraries from shared source material could easily pass this test.

[All fragment pairs](results/overlap_full_pairs.csv) · [REST groups](results/overlap_rest_full_pairs.csv) · [Within-run blocks](results/overlap_full_within.csv) · [Restricted transcript subset](results/overlap_targeted_summary.csv) · [REST subset](results/overlap_rest_targeted_summary.csv)

**A precise question for the authors**  
Were any day-seven WT, AR-97Q or scramble-control libraries in the two GEO series prepared from the same animals, tissues, RNA aliquots or related litters? What does the replicate number track across experiments? A coded crosswalk for these 18 libraries would resolve whether they can count separately in joint analyses. This is a question for verification. No message was sent.

[Mathematics and reproduction](pairing-methods.md)
