# Separating a repeatable neonatal expression difference from a response to testosterone

[Question fixed before projection](axis-plan.md) · [Hirunagi et al.](https://doi.org/10.1038/s41467-026-70244-2) · [Influence of one sample](t01.md) · [All comparisons](results/axis_comparisons.csv)

> **Dependence update.** The individual [sample residuals](results/mouse_pair_arm_pairs.csv) pair by number across both WT and 97Q and also across scramble controls. Treat the following as cross-file agreement with possible reuse of biological material. The two nominally disjoint groups may be paired. In particular, the original negative projections can reflect correlated errors in two measurements of controls with opposite signs. [Results after removing all matched contributions](pairing.md) · [Plan](dependence-plan.md).

**The broad prediction failed in the original analysis.** The neonatal difference between untreated AR-97Q and wild type looks similar across two accessions. However, the extra difference associated with testosterone in AR-97Q mice points in a different direction from that shared change. A narrower finding holds. The **13 maturation genes** in Supplementary Fig. 10 follow the genotype difference more closely, especially the three genes selected for PCR. A specific expression program can respond even when the broader expression profile behaves differently.

These are small, post hoc analyses of expression in whole mouse spinal cord. The study also measured other outcomes. The comparison below cannot establish whether testosterone improves or worsens function.

## Why use two separate estimates?

The plot in Supplementary Fig. 10b and our [distance check](t01.md) show a larger expression-space separation between testosterone-exposed mutants and WT than between untreated mutants and WT. Distance alone cannot answer whether the added displacement is more of the same change. Simply comparing 97Q minus WT with treated minus 97Q in the same cohort can produce spurious disagreement, since each error in 97Q enters the differences with opposite signs.

We therefore used the day-seven 97Q minus WT difference from a **separate set of libraries** to define the direction of interest. Study A is [GSE261519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261519). Study B is [GSE286003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286003). The measurements have distinct run and file identifiers. They come from the same laboratory. Independent pedigrees and sample-level covariates are unverified.

## Whole spinal cord

A projection of 1 means a target change has the full measured size of its reference in that particular direction. Zero means no component in that direction. Negative values indicate an opposing component. The cosine gives directional alignment from −1 to 1 independently of size. These are geometric measures. In particular, a projection of −0.36 cannot be read as 36% clinical rescue.

| Day-seven 97Q − WT reference | Comparison | Projection | Range after any one sample omission | Cosine |
|---|---|---:|---:|---:|
| A | B, 97Q − WT | +0.578 | +0.479 to +0.651 | +0.593 |
| A | B, testosterone 97Q − WT | +0.495 | +0.303 to +0.567 | +0.438 |
| A | B, testosterone 97Q − untreated 97Q | **−0.084** | −0.186 to +0.007 | **−0.090** |
| B | A, 97Q − WT | +0.609 | +0.503 to +0.678 | +0.593 |
| B | A, AR-ASO 97Q − untreated 97Q | −0.361 | −0.436 to −0.225 | −0.377 |
| B | A, AR-ASO 97Q − WT | +0.248 | +0.169 to +0.384 | +0.283 |
| Average of A and B | A, Rest4-ASO − scramble | −0.183 | −0.366 to −0.031 | −0.159 |
| Average of A and B | B, Rest-ASO3 − scramble | −0.158 | −0.327 to −0.011 | −0.182 |
| Average of A and B | A, 13 weeks, 97Q − WT | −0.057 | −0.124 to +0.006 | −0.034 |

Of 14,713 genes in the main comparison, **10,788 (73.3%)** point the same way for the two untreated genotype contrasts. Spearman correlation is +0.600. For the additional testosterone difference, 6,970 point the same way as in A, with correlation −0.065. The cosine squared for this additional change is 0.008. Thus less than 1% of the measured squared displacement lies along the measured A direction. Noisy references can underestimate alignment. This analysis does not establish a true zero or a protective response.

Removing the [T_01 outlier](t01.md) gives a projection of **−0.016**, still close to zero. All 11 whole-dataset specifications have a nonpositive point estimate for that contrast. The negative values become larger without sample centering (−0.242) or after scaling only for the mitochondrial share (−0.122). The sign is sensitive to some sample omissions. Deleting the 100 largest absolute contributors leaves genotype alignment at +0.559 by cosine, the added testosterone effect at −0.035, and the AR-ASO effect at −0.343. This trimming is diagnostic and is recomputed separately for each comparison.

[Sample influence](results/axis_influence.csv) · [Per-mouse scores](results/axis_scores.csv) · [Trimming](results/axis_trim.csv) · [Contributors](results/axis_contributors.csv)

## The selected genes give a different answer

The table gives cosines for the same calculations restricted to previously defined genes. Each panel uses its own reference on those genes. These genes need not satisfy the whole-transcriptome median or chromosome filters.

| Panel | 97Q − WT in B vs A | Additional testosterone effect vs A | AR-ASO effect vs B |
|---|---:|---:|---:|
| 13 maturation genes | +0.938 | **+0.556** | −0.823 |
| Kcng4, Rab37, Tmod1 | +0.943 | **+0.959** | −0.829 |
| Six long genes | +0.935 | −0.173 | −0.898 |
| 221 neuronal references | +0.820 | +0.139 | −0.656 |
| 77 myelin references | +0.918 | −0.137 | −0.835 |
| Ten oligodendrocyte markers | +0.997 | −0.607 | −0.929 |

The 13-gene expression ratios for the untreated genotype difference are 0.803 and 0.779. The extra testosterone contrast is 0.926 and the AR-ASO contrast is 1.193. The ten oligodendrocyte markers show 0.568, 0.575, 1.063 and 1.515, respectively. Opposing ratios on the last panel could reflect how the most abundant cell populations or their RNA contribution vary. They do not by themselves reveal how many oligodendrocytes were present.

The 13 genes were selected using information about these samples. Two methods of measuring the same three genes in this paper should not be counted as independent panels. A more discriminating question is whether the pattern generalizes to a development program defined outside this SBMA study. [Test against normal maturation](patel-plan.md).

[Panel details](results/axis_panels_primary.csv) · [Without centering](results/axis_panels_raw.csv) · [Centering on all expressed labels](results/axis_panels_all_symbols.csv)

## How much can nine animals per main file tell us?

Each principal contrast uses **three animals per arm** in each dataset. A fixed reference allows only 20 balanced assignments of the six target samples. We also recomputed the reference for every possible assignment within its own six samples. Two of the resulting 400 assignments have a dot product at least as positive as the observed transfer of genotype. Only two have a product at least as negative for the AR-ASO comparison. For the added testosterone difference, 352 of 400 have a product at least as positive. When the reference is fixed, those counts are 1/20, 1/20 and 16/20 in the respective directions. Reversing both label sets leaves a dot product unchanged.

For the two REST comparisons, using the two-study reference gives 8,000 joint assignments but only **20** with the source labels held fixed. Both observed negative products have four as-negative-or-more target assignments out of 20. The number of joint assignments should not be mistaken for experimental replication. No randomization, exchangeability, independence of target genes, or family-wise significance is assumed.

## Reproduction

[axis.py](axis.py) uses the [run and sample checks](read-methods.md) and [panel definitions](cord.py). Inputs are logs of TPM plus 0.5. Select unique labels mapping to a single autosome and median TPM ≥ 1 over the 18 main day-seven samples without looking at the arm. Subtract within each study the sample median deviation from per-gene means over its nine main samples. Apply that fixed per-gene reference to additional arms of that study, taking each additional sample's median deviation separately. Use the three unweighted animal means in each arm to form each vector of differences.

For reference vector d and target vector y, projection = dᵀy / dᵀd and cosine = dᵀy / (‖d‖ ‖y‖). A joint reference averages the two vectors before calculating either quantity. The reference changes across rows and the values should not be used for a between-drug ranking. The program verifies the projection independently from mean sample scores and from sample inner products. Variants change the threshold, chromosome selection, offset, centering or scaling. The exploratory later and AR-24Q comparisons use [separately submitted groups](cord.md).

```sh
python3 axis.py GLIA MATURATION DEVINE results
```
