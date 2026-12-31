# Recalculating the possible control pairing

[Results and interpretation](pairing.md) · [Initial comparison](axis.md) · [Materials and reference labels](read-methods.md)

## What a matched product does

For centered log expression vectors X and Y with g genes, write the average product as P(X,Y) = XᵀY / g. For differences of two group averages, expand the product into four terms, each a signed mean over 3 × 3 pairs of samples. If two groups might be the same biological samples in the same order, replace their nine-pair average by the mean over the six combinations with **different sample numbers**. Retain the original signs. Leave the other group products unchanged.

Agreement from shared controls enters with a positive sign if both comparisons subtract them. It enters negatively if one subtracts the control and the other adds it. Removing the potentially repeated observations should therefore have different consequences in different rows. The measured A-to-B WT and untreated 97Q agreement is the largest among alternative numbering schemes when expressed as the matched component. Excluding those same numbers gives the smallest adjusted agreement among the 36 mappings we examined.

An independent calculation in [disjoint.py](disjoint.py) splits the indices of each potentially shared group into two nonempty, nonoverlapping parts. Assign the first to the source difference and the other to the target difference. With one common group there are six choices, with two there are 36. The average of their products has to equal the excluded-pair answer because each unequal pair receives equal total weight. The program checks equality within 10⁻⁹ and recovers the original unadjusted projections. Different splits are strongly dependent. Preprocessing and feature selection are fixed across splits. The result is a sensitivity analysis under a specific model of correspondence, with no claim of independent validation.

The projection in the figure divides each product by the original measured P(X,X). For the scaled product we use the original square root of P(X,X) P(Y,Y). These denominators are fixed as pairs are removed. The latter ratio can leave the usual cosine range, especially on small panels. As a further diagnostic, remove all self-products in the source and target squared lengths. This also equals subtracting the sum of the two within-arm variances divided by three, averaged over genes. The resulting signal-power estimates are unstable with only three observations. The genotype product divided by the geometric mean of the two estimated signal powers is 1.068, illustrating the hazard. A ratio above one has no interpretation as a correlation. We omit this ratio when either estimated power is nonpositive.

## Matching

[mouse_pairing.py](mouse_pairing.py) takes the shared TPM symbols, computes the primary [autosomal transformation](axis.py) and subtracts arm means. Within a three-by-three matrix, the six possible diagonals give mean similarity scores. Average the WT and 97Q assignment scores in all 36 combinations for the combined diagnostic. Use labels from the deposited column names and the [GSM ledger](results/cord_ledger.csv). Other metrics include Pearson, Spearman, sign agreement, negative median absolute distance and negative root mean square distance. Higher values imply closer similarity. With the means subtracted, the vectors within a group sum to zero. Each diagonal is thus constrained by other cells and no sample-wise null distribution is assumed. The field `expected` refers only to the two arm pairs specified in advance.

[pair_specificity.py](pair_specificity.py) takes the eight remaining triplets, subtracts their within-arm means and projects the matched groups off zero through 16 directions of largest variance. It also tests whether the label of the highest or lowest observation matches among genes passing an extreme-gap threshold in **both** studies. The high and low events are counted separately. A three-label permutation makes the expectation one-third conditional on the selected genes. These choices were made after seeing the initial pairing.

## Fragment comparison and commands

[overlap_reads.py](overlap_reads.py) uses the official NCBI reader to check the exact same block hashes. A single row consists of two 101-base strings in the original order. Count exact matches without reversing mates or modifying bases. A set intersection counts distinct strings, and an additional diagnostic uses their minimum multiplicity. The total across pairwise intersections must equal the sum over all distinct strings of k(k−1)/2, with k the number of libraries containing the string. Each set of twelve has 66 pairwise comparisons and 36 within-run pairs of blocks. For `targeted` use the broader [87-label selection](strand_select.py) that includes all prior marker candidates and potential nonunique matches. Low counts limit its informativeness. A negative result cannot exclude biological pairing.

Recreate [the earlier input tables](read-methods.md) first, then use the same GLIA, MATURATION, DEVINE and INDEPENDENT folders. Use a separate local working folder STRAND. The program keeps a compressed subset of public mouse reads in that scratch directory. Only summary results belong in the distributed tables. Python 3.12, pandas, NumPy, SciPy and Matplotlib are used in addition to the read tools. Full mode accepts a final argument with a directory of local SRA archives. The 87-label screen is needed only for the targeted modes.

```sh
python3 mouse_pairing.py GLIA MATURATION DEVINE results
python3 pair_specificity.py GLIA MATURATION results
python3 disjoint.py GLIA MATURATION DEVINE results
python3 overlap_reads.py results full
python3 overlap_reads.py results rest_full
python3 strand_select.py GLIA INDEPENDENT STRAND all
python3 overlap_reads.py results targeted STRAND
python3 overlap_reads.py results rest_targeted STRAND
python3 paired_plot.py results
```
