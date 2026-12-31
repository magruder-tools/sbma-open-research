# A coordinated Hox shift fails the broader spatial test

**Practical question for anyone comparing these libraries** · Were the same spinal levels included, and were litter, tissue handling and time of collection balanced? These data raise the question. They do not identify where any sample came from.

[Hirunagi et al.](https://doi.org/10.1038/s41467-026-70244-2) use thoracic cord in several microscopy analyses. The RNA-seq methods say mouse spinal cord. We found no per-library level in the GEO information checked for [GSE261519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261519) (A) and [GSE286003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286003) (B). We have no evidence of a collection error. Hox expression can change with cell type, normal development and regulation even at the same spinal level.

![The individual points and external comparisons](results/hox.svg)

## What was predicted

A scan first drew attention to Hoxa5. Before opening the other 38 Hox measurements as a group, we [specified](position-plan.md) comparing Hox groups 3–5 to 9–11 and [predicted](segment-plan.md) parallel changes among other genes enriched at rostral versus caudal levels. The three focal comparisons are Rest4-ASO versus scramble in A, Rest-ASO3 versus scramble in B, and testosterone versus untreated 97Q in B. Each contains three libraries per group. The two scramble groups have [similar individual profiles by number](pairing.md).

We found **a real pattern in these files and weak support for the proposed explanation**. Across all 39 genes the rank correlation of paralog number with the change in RNA is +0.535, +0.474 and +0.580. Earlier numbers tend to fall, later numbers to rise. This is a summary of related genes, not 39 independent observations. Of 26 numbered Hox genes meeting the abundance and mapping rule, 10 are in groups 3–5 and four in 9–11. The rest contribute to the rank check only.

The score subtracts the average log₂ RNA in groups 9–11 from the average in groups 3–5 and divides by two. A change of −0.5 corresponds to halving the ratio of the two geometric means using TPM + 0.5. With **Hoxa5 removed**, these are the changes.

| Comparison | Score change | Smallest to largest after omitting one library | Lower cross-arm pairs |
|---|---:|---:|---:|
| Rest4 vs scramble | −0.460 | −0.554 to −0.274 | 9/9 |
| Rest3 vs scramble | −0.377 | −0.595 to −0.193 | 6/9 |
| T vs 97Q | −0.381 | −0.469 to −0.290 | 9/9 |
| AR ASO vs 97Q | +0.144 | +0.075 to +0.207 | 2/9 |
| 24Q vs WT | −0.316 | −0.565 to −0.051 | 7/9 |
| WT week 13 vs day 7 | −0.495 | −0.652 to −0.341 | 9/9 |

The three focal signs survive removing any one Hox cluster, changing the offset among 0.1, 0.5 and 1, and dividing the potentially paired scramble controls into six disjoint allocations by number. The smaller-repeat and separate age comparisons also shift. These findings argue against using this score as an SBMA-specific response. A change in one condition also does not imply reversal of the small 97Q versus WT difference. [All results](results/segment_order.csv) · [Omissions](results/hox_influence.csv) · [Control splits](results/hox_splits.csv)

## Where the spatial prediction failed

For an independent test we used three outside studies. In every primary comparison we required the 100 genes most enriched rostrally to decrease on average and 100 most enriched in the other direction to increase. We excluded all numbered Hox loci, selected by external effect size only within the expression and mapping limits and checked both directions separately. **None of the primary panels showed that two-sided response in all three focal contrasts.** The V2a-positive subgroup has negative scores throughout, but both component means increase in each comparison. In the age-matched brachial panel the testosterone result goes in the opposite direction to prediction (+0.075 and −0.025). [Panel means, medians and size checks](results/segment_scores.csv) · [Selected genes](results/segment_members.csv) · [Whole-set comparisons](results/segment_alignment.csv)

The references themselves disagree. Excluding Hox, the rank correlations of the two P8 directions with one another, P8 brachial with adult, and P8 brachial with V2a-negative are +0.739, +0.043 and +0.091. The two P8 contrasts share the very same libraries. The original Hoxa5 has log₂ change −0.886 (SE 0.993) in P8 brachial motor neurons versus the other two regions, versus +1.256 in adult cervical compared to lumbar tissue and +1.991 in the neonatal negative fraction. This is a warning against judging anatomy from a single RNA direction. [Reference agreement](results/levels_agreement.csv) · [Uncentered Hox coefficients](results/levels_Hox.csv)

## Reproduction and limits

- [GSE174709](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE174709) and [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8940177/) cover P8 wild-type brachial, thoracic and lumbar motor neurons, three per group. Use the deposited brachial effect, reversed lumbar effect and separate thoracic check. The Hoxc8 and Hoxa10 directions support this reading of the comparison labels. Use unique ID to symbol mappings from the [NCBI mouse gene file](../glia/sources.tsv). We did not independently reconstruct P8 counts. No P8 contrasts are entered as independent cohorts.
- [GSE135539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE135539) and [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8171115/) supply **five** untreated wild-type cervical and lumbar pairs. Mice 156, 181, 220 and 182 were 448–485 days old in batch one. Mouse 250 at 507 days in batch two also qualifies. Equal-weight within-pair differences cancel additive batch effects. Removing pair five restricts this to batch one.
- [GSE108775](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108775) and [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8601153/) cover sorted V2a-negative and positive fractions. Each level has two P0 and one P1 column per fraction. The P1 count suffix is 1 while some GEO P1 titles say replicate 2 or 3. Compare by tissue, fraction and age. We did not assign the P0 replicates to individuals. File omissions here remove the same suffix at both levels, without claiming animal matches. [Metadata](results/levels_metadata.csv)
- Use normalized count means ≥10, median TPM ≥1 in the same 18 P7 libraries as the [axis analysis](axis.md), and autosomal symbols. Count normalization uses median ratios over positive rows, log₂(count + 0.5), with total-count and offset alternatives. The published P8 tables supply base means. Center the external differences by their eligible median. In the exploratory concordant set rank only sign-consistent genes by mean percentile over the three primary references, taking one vote per study. The rank denominator includes the full common set. Reallocations are descriptive, and no test treats correlated genes, transcriptomes or split comparisons as extra animals.
- No adjustment for age or cell mixture is identified from these data. An independent maturation comparison and additional composition checks remain [proposals](patel-plan.md). Their results are unknown. The present spatial check is insufficient to subtract a regional effect or attribute mechanism.

Run from this directory with the [existing input setup](read-methods.md), the [maturation manifest](maturation.tsv) and a folder with the checked NCBI mouse gene file. Run `python3 segment.py GLIA MATURATION GENEINFO OUTPUT`, then `python3 hox_check.py OUTPUT` and `python3 hox_plot.py OUTPUT`. [Reference contrasts](levels.py) · [Panel analysis](segment.py) · [Sensitivity analysis](hox_check.py) · [Figure](hox_plot.py)
