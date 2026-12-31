# Does Fam135b mark a particular part of the spinal cord?

[Initial question](pool-plan.md) · [Mouse cord transfer plan](cord-plan.md) · [Study and source tables](https://doi.org/10.7554/eLife.84596) · [GSE217297](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217297)

The developmental mouse data give a reason to **record spinal level and check cell identity before pooling motor neurons** in studies of FAM135B. RNA for this gene falls in one segment and rises in the other in the same genetic comparison. Uts2b, a separate motor-neuron marker, falls in both. There is no SBMA group in this study. A change in the abundance of different motor pools or neighboring cells could also produce this pattern.

## The comparison

We used 12 embryonic day 12.5 ventral spinal cord preparations, three per group per level. These tissues are enriched for motor neurons. The comparison is Isl2-null divided by **heterozygote**. Each number is the ratio of geometric means after adding 0.5 TPM to each value. A panel averages the log changes with equal weights. Ratios below 1 indicate lower abundance in the null group.

| Gene or panel | Brachial | Lumbar | What to check |
|---|---:|---:|---|
| Fam135b | 1.237 | 0.675 | 8 of 9 brachial cross-group comparisons higher, all 9 lumbar lower |
| Uts2b | 0.538 | 0.460 | All 9 lower at each level |
| Uts2 | 0.675 | 0.690 | Brachial mean under 1 TPM in each group |
| Isl2 | 0.754 | 0.801 | Residual annotated RNA does not measure functional protein |
| Prkg1 | 1.340 | 0.965 | Brachial increase |
| Mnx1 | 1.188 | 0.996 | No equivalent lumbar decrease |
| Chat | 0.979 | 0.774 | Some shared movement in lumbar cord |
| Six motor genes | 1.027 | 0.844 | Mnx1, Isl1, Isl2, Chat, Slc18a3 and Slc5a7 |
| Five neuronal genes | 1.224 | 0.937 | Snap25, Tubb3, Map2, Elavl3 and Rbfox3 |
| Six long genes | 1.101 | 0.876 | [Previously selected panel](../glia/probe-plan.md) |

[Measurements, arithmetic means, group omissions and exact allocations](results/pool_targets.csv) · [Panel results](results/pool_context.csv)

The Fam135b ratio of lumbar to brachial fold changes is **0.546**. Dropping any one preparation per group across all four groups gives 0.390–0.733. Because the metadata do not establish pairing between regions, we also examined all 36 ways to pair within genotype. For each possible pairing, the lumbar-minus-brachial log difference is smaller in the nulls in at least 8 of 9 cross-genotype comparisons. These are correlated comparisons. The result also holds for FPKM with an offset of 0.5 (0.631). Raw TPM means are 10.77 versus 8.49 brachial and 4.68 versus 7.22 lumbar. [Sensitivity analyses](results/regional_difference.csv)

A useful caution emerged after seeing the values. Relative to the five neuronal genes, the two Fam135b changes are **1.01 and 0.72**. Relative to the six motor genes they are **1.20 and 0.80**. The increase in the brachial preparation is therefore sensitive to the choice of reference. Neither reference perfectly controls cell composition. Carrying forward just the lumbar decrease could also give a misleading impression of a general relationship.

## What is already in the paper?

The authors report 140 brachial and 159 lumbar lower genes using log₂ change below −0.5 and **raw** p < 0.05. They then intersected with previously observed motor-neuron genes. The two lists in Supplementary File 3 have 53 and 96 members with nine shared. The paper already discusses Fam135b and its disease associations. Its reported lumbar coefficient is −0.542 with nominal p = 1.63 × 10⁻⁶. The separate regional comparison here is exploratory and post-selection. The absence of a brachial entry in a downregulated list could not by itself have established a regional difference.

We matched every selected ID to the archive. Using the log TPM comparison, 52/53 and 96/96 point down in their defining segment. Just 38/87 lumbar-only genes point down in brachial tissue, with 48 up and one tie. The two lists have 44 and 87 unambiguous human mappings by the [MGI rule](methods.md). [Membership](results/pool_orthologs.csv) · [Agreement](results/pool_agreement.csv)

**Rank is less stable than direction.** The correlation of the 96 lumbar log changes with the printed coefficients is −0.089 at offset 0.5 and +0.712 at 0.1. Among the 44 with median TPM ≥ 1, it is +0.753 at 0.5. The chosen offset can reshape the ranking of very low signals. These are different measures of abundance, and the genes were selected using the original data. The correlations are descriptive. [All offsets, scales and thresholds](results/regional_rank.csv)

## Reproduction

Authenticate the [archived inputs](maturation.tsv) and the [article supplement and MGI table](sources.tsv) with the instructions in [methods](methods.md). The 12 files each have 45,777 distinct Gene IDs. Six IDs occur multiple times in at least one file. Excluding them everywhere leaves 45,771. [File accounting](results/pool_inputs.csv)

```sh
python3 pool.py /path/to/maturation /path/to/devine results
python3 interactions.py /path/to/maturation /path/to/devine results
```

[Pool code](pool.py) · [Regional sensitivity code](interactions.py) · [Comparison definitions](contrasts.py) · [Human hypothesis](pool-plan.md)
