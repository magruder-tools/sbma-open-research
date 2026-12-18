# How much RNA reversal survives a change of samples?

**H09a–e · 18 December 2026, 21:16–21:33 UTC · Preliminary, AI-assisted reanalysis of a preprint dataset.**

**Retain evidence for a subset of opposing changes. Count fewer of them as evidence for overall restoration.** The percentage reversing can exceed 80% even under reassigned labels. Using separate fly libraries to select genes and measure reversal cuts that baseline to about 49%. A signal remains. The size and stability of the broader expression change depend on the tissue.

![Observed and permuted reversal frequencies with shared and separate scoring libraries](opposition.svg)

[Richardson et al., preprint v1, 24 October 2026](https://doi.org/10.64898/2026.10.23.761456) report improved longevity with muscle expression of human androgen receptor (AR) carrying SUMO-site changes in a fly model of SBMA. They report limited motor effects and a **subset** of opposing RNA changes. We checked the [indexed abstract](https://api.biorxiv.org/details/biorxiv/10.64898/2026.10.23.761456), the [GEO summary and design](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352020), all sample descriptions, the deposited matrix and the read subsets below. The preprint PDF was unavailable in this check. We are testing a measurement question. These are our statistics and gene selections. We did not reproduce or dispute a specific percentage from the authors.

## H09a and H09d · A join error with a testable resolution

The matrix includes five biological replicate libraries per tissue per group, female flies at day 7. Compare expanded Q112 with Q20 and expanded Q112 bearing changes at SUMO sites. A fourth comparison group is w1118. Heads and thoraces need separate analyses. Neither tissue is a purified cell type. Biological replicates are the reported libraries. Individual flies and paired head–thorax effects cannot be counted here.

The second Description field for [GSM10147644](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10147644) and [GSM10147649](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10147649) names the same column, `A104ARQ112-1`. The titles and genotypes differ. The distinct column `A104SUMO-1` has no unique claimant. The other 38 entries and the expected Q112 entry follow the naming scheme. Our parser stopped at the conflict. Before outcomes we chose to follow unique column names and test both a swap and omission.

**Read test.** We mapped the first 250,000 first mates of [SRR41339300](https://www.ebi.ac.uk/ena/browser/view/SRR41339300) and [SRR41339295](https://www.ebi.ac.uk/ena/browser/view/SRR41339295) to fly cDNA. Across the ten head Q112 and SUMO columns, the title-based assignment wins **first of 90** ordered pairs with all six mapping and abundance filters. At the broadest setting the swap ranks 85th. For each gene, predict the allocation of its two-run count in proportion to each candidate's normalized abundance times mapped depth. Add half a count to each candidate cell before normalization. Sum conditional log scores. This is matching against a matrix derived from the same RNA. Its score is not an independent significance test.

We also looked for evidence at the AR sites with both mates. Neither site had informative reads matching the flanks of [M20132.1](https://www.ebi.ac.uk/ena/browser/view/M20132.1) in these prefixes. See [UniProt P10275](https://www.uniprot.org/uniprotkb/P10275/entry), SUMO annotations at 388 and 521. Reference numbering changes with the tract. Construct sequence differences, low expression and partial coverage remain possible. **High confidence in the title-to-column interpretation, no genotype confirmation. 4/10** for anyone building an automated import. We have no evidence that the duplicated field affected the published analysis.

## H09b · Choose on one set of libraries and score on another

Use log₂(CPM + 0.5) among features with tissue mean CPM ≥1. A noisy gene high in Q112 is more likely to look lower in both other groups. The same error then enters two contrasts with opposite signs.

1. Select the 200 largest absolute differences between three Q112 and three Q20 libraries. Compare Q112-SUMO (all five) with the **same three** Q112, then the **remaining two** Q112. Count changes opposing the selected direction. The Q20 and Q112 selection means themselves are never reused in the second contrast.
2. Average over the 100 overlapping choices. These are not 100 replications. Independently for each tissue, reassign the ten expanded libraries in all 252 ways, repeating selection and scoring. Experiments with differing dispersion or allocation by genotype need not be exchangeable. The reassignments are reference calculations under that assumption.
3. Multiply the training Q112 − Q20 contrast by the held-out Q112 − SUMO contrast for each selected gene and add. A positive sum means movement toward Q20 along the selected expression direction. A large move elsewhere can coexist with this signal.

| Tissue | Same Q112 | Held-out Q112 | Median reassigned, same → held out | Reassignments ≥ observed held-out fraction | ≥ observed continuous sum |
|---|---:|---:|---:|---:|---:|
| Head | 80.1% | 61.8% | 75.5% → 48.7% | 20/252 | 1/252 |
| Thorax | 91.2% | 66.2% | 81.9% → 48.5% | 27/252 | 6/252 |

**A correction to our expectation.** We expected more directional reversal in heads. The primary sign fractions were higher in thorax. The selected direction itself reproduced in held-out Q112 vs Q20 for 88.3% and 70.8%, respectively. With 50, 200 and 1,000 genes under three normalizations, held-out reversal ranged from 61.8–68.7% and 54.4–75.7%. In an additional sensitivity excluding each Q112 library and selecting on only two remaining Q112, the continuous sum stays positive throughout. The thorax fraction reaches 49.8% in one deletion. Multiple statistics and sensitivities were tried. Treat the continuous result as supportive and exploratory.

### Does the overall expression profile get closer?

The squared distance between noisy group means overstates separation by the sum of each group's gene-wise variances divided by its sample size. Subtract these terms, or equivalently use products across distinct libraries only. The code verifies both calculations. This removes a sampling term for fixed features and independent libraries, conditional on preprocessing. It does not remove shared batches or guarantee a positive estimate in small samples.

| Tissue | Features | Plain squared distance to Q20, Q112 → SUMO | Corrected | Difference, positive means closer | Range after omitting any one library | Two-sided reassignment |
|---|---:|---:|---:|---:|---:|---:|
| Head | 9,312 | 468.70 → 307.30 | 314.42 → 195.34 | +119.08 | +50.99 to +193.62 | 44/252 |
| Thorax | 9,533 | 663.38 → 483.87 | 77.96 → 227.97 | −150.00 | −383.18 to +107.48 | 228/252 |

The head gap falls an estimated **37.9% in squared units** (21.8–46.0% after any one deletion), 41.2% omitting the disputed pair and 53.7% swapping them. Eight processing specifications give 32.5–52.6%. The head estimate meets our directional criterion of over 25% with stable sign. Precision is modest. Restricting exchanges to matched replicate numbers gives 8/32 two-sided for head, though genuine pairing is undocumented. Relative to w1118 instead, estimated squared distance falls 12.5% in head and rises 8.7% in thorax. Distances to w1118 are much larger. Differences shared by human AR lines, expression drivers or background could matter.

**Why a positive projection can coexist with a larger gap.** On all genes let X = Q112 − Q20 and Y = Q112 − SUMO. The distance reduction is 2 X·Y − ||Y||². The corrected thorax cross-product is +92.50, but movement costs 335.01 squared units. The baseline estimate can cross zero on a deletion. Avoid a percentage for thorax or a claim of harm.

## H09c and H09e · What is unusual about one thorax library?

Q112 replicate 3 contributes 5,904 of 8,680 squared deviations from the five-library Q112 mean in thorax. Omitting it gives +107.48 or 32% smaller corrected distance. Keep it in the primary calculation. The direction of the whole-profile result is fragile.

* **Read position.** Align 150,000 first mates per Q112 thorax library. For 210 cDNA transcripts ≥5 kb represented by ≥3 mappings in every library, average alignment midpoint as a fraction of transcript length within each transcript, then give each transcript equal weight. Replicates 1–5 give .640, .661, .662, .627, .629. Replicate 3 resembles 2. A quality ≥20 restriction leaves only 32 transcripts and puts 2 above 3. This does not show a unique broad loss at the 5′ end in 3. Severe dropout could itself remove transcripts from this check. The raw run for 3 best matches the expected count column on these reads. Other individual matches are ambiguous.
* **Length.** The rank correlation between replicate 3's difference from its four peers and longest annotated cDNA length is −.66 across 9,302 features with tissue annotation. Long neural genes are depleted. We sought evidence beyond length.
* **External tissue markers.** [FlyAtlas 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC8728208/), [2025 workbook](https://motif.mvls.gla.ac.uk/downloads/FlyAtlas2_gene_data_2025.xlsx), sheet FPKMs 2025, columns A–AI. Rank genes with ≥5 FPKM in each of 16 adult female tissues by enrichment over the other 15, adding 1 to each mean. For each top-100 gene subtract the median peer difference in five genes near it in longest log₂ length and reference expression. Scales are 0.25 log₂ length and 0.5 log₂ expression using Q20 and SUMO for reference. Controls can be reused. Restricting to close matches and changing set size to 50 or 200 gives the same directions.
* **Result.** Median adjusted differences are −1.89 log₂ for ganglion (99/100 negative), −1.67 for brain and +1.87 for tubule (96/100 positive). Among the 20 thorax libraries, replicate 3 has the lowest ganglion and highest tubule score relative to its own group peers. Reference markers overlap. The gene counts are descriptive. Anatomical composition, transcript integrity and genuine genotype-related heterogeneity all remain possible. No evidence here identifies a particular dissection error.

**Current impact 5/10 for H09b–c, 4/10 for H09e. Potential 7/10.** For SBMA modelers, report held-out movement, dispersion and functional outcomes separately. High confidence in the matrix arithmetic, moderate in a selected directional signal, low in tissue mechanism. Repeating the experiment with independent runs balanced within genotype, documented tissue boundaries, measured AR protein and paired functional outcomes would be decisive. In mice, [Chua et al.](https://www.jci.org/articles/view/73214) Figs. 6–9 already show why an endurance gain need not imply broad return toward normal RNA. The studies differ in organism, sex, tissue and design.

[Reproduction, timing and source checks](METHODS.md)
