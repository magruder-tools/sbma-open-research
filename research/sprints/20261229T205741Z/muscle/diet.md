# When does a muscle gene look rescued?

**Exploratory mouse reanalysis · 29 December 2026.** [Rocchi et al., 2016](https://doi.org/10.1007/s00401-016-1550-4) · [2023 follow-up](https://doi.org/10.1038/s41467-023-36185-w) · [GSE68441](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE68441) · [Methods](methods.md)

**Specify the control before interpreting a return to normal.** A value can resemble that of controls on normal chow while still differing from controls on the same diet. This matters when reading rescue tables and transporting a score from another intervention. The published supplement labels its common baseline. The calculations below ask additional questions. Neither the expression contrasts nor the selection calculations give human diet advice.

GEO lists male quadriceps at 180 days. There are five mutant mice per arm, five control arrays on normal chow and four on high fat. The original study refers to both control genotypes in different contexts. We follow the accession's control labels and avoid asserting the exact background of every specimen. The follow-up refers to 24 weeks and to the same accession. It already describes high Sln. Do not count it as another array cohort.

## D1 · A quantitative example

Both columns of [the gene supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC4911374.1/401_2016_1550_MOESM4_ESM.xlsx) use normal-chow controls. All **1,672** log₂ fold changes agree to within 0.000000006 with the matrix. All 16 [isoform table](https://pmc-oa-opendata.s3.amazonaws.com/PMC4911374.1/401_2016_1550_MOESM5_ESM.xlsx) pairs have a unique matching probe and the same denominator convention.

| RNA | Mutant N / control N | Mutant H / control N | Control H / control N | Mutant H / control H |
|---|---:|---:|---:|---:|
| Myh7 | 6.26 | 0.77 | 0.20 | **3.79** |
| Tnnt1 | 5.63 | 0.95 | 0.34 | **2.79** |
| Tnni1 | 5.52 | 0.96 | 0.45 | **2.11** |
| Atp2a2 | 3.07 | 1.30 | 0.74 | **1.74** |
| Atp2a1 | 0.67 | 0.61 | 0.90 | **0.67** |
| Sln | 10.80 | 15.71 | 1.15 | **13.68** |

N is normal chow and H is high fat. For Myh7, mutant expression itself fell to 12% of the N level. Controls fell too. Only 13/20 same-H comparisons put the mutant above the control, and deleting one of each yields 1.08–20.39×. The substantial heterogeneity is visible in the [sample table](results/diet_isoform_values.csv). A bulk slow-fiber marker can change through altered composition, sampling or expression within fibers. This analysis does not re-evaluate the paper's independent pathology and functional observations.

For **836 selected probes**, the number moving strictly more than halfway to the reference (absolute log₂ gap) changes from 83 with a common reference to 143 with matched controls. Only 62 qualify both ways. Of 452 vs 533 moving closer by any amount, 399 overlap. Neither definition is a validation rule. The table selected for initial differences. [Sheet check](results/diet_sheet.csv) · [Both definitions](results/diet_reference.csv) · [Isoforms](results/diet_isoforms.csv)

## D2 · Distinguish a ratio from its denominator

The [earlier forecast](../../20261227T035437Z/reversal/ar-plan.md) held on N and generalizes descriptively to H.

| Within-array ratio | N genotype gap | H genotype gap | Pairs higher on N / H |
|---|---:|---:|---:|
| Sln / Atp2a1 | 16.05× | 20.31× | 25/25 and 20/20 |
| Sln / Atp2a2 | 3.52× | 7.85× | 23/25 and 20/20 |
| Sln / Chrng | 10.50× | 10.57× | 25/25 and 20/20 |

The relative increase in the second ratio is largely a fall in Atp2a2. Within mutants, H/N is 1.46 for Sln, 0.42 for Atp2a2 and 3.45 for their ratio. A second raw Atp2a2 probe absent from the normalized matrix gives a similar pattern. Deleting one array from **every** arm allows a sign change in all three diet-by-genotype interactions, even though the within-diet differences for the pump ratios persist. [Contrasts](results/array_contrasts.csv) · [Sensitivity by probe](results/array_changes.csv)

## D3 · Is this just the survivor problem?

This is a sensitivity calculation **conditional on strong assumptions**. Diet started at day 40. The paper reports median survival of 161 and 322 days for mutant mice on N and H. [Fig. 5g](https://pmc.ncbi.nlm.nih.gov/articles/PMC4911374/#Fig5) reports 27 and 24 mutant animals and shows about 44% and 67% survival at day 180. No linkage to the animals providing the arrays, numerical risk table or individual censoring history is available in that plot. At day 168 the H curve is near a step around 79–83%. These ages are not interchangeable.

Suppose diet assignment is comparable, H never prevents an individual from reaching day 180 who would reach it on N, the survival rates transport to this experiment and five samples represent each arm's survivors. Then roughly two thirds of H survivors would also have survived on N. Keeping either the lowest or highest such fraction of log₂ expression gives empirical [Lee-style trimming](https://doi.org/10.1111/j.1467-937X.2009.00536.x) bounds among these common survivors.

* For Sln, H/N among affected mice spans **1.14–1.82×** under those assumptions. Allowing an omission per arm takes the lower end below one. Allowing individual survival harm and using the smallest compatible overlap gives **0.61–3.39×**. The sign is fragile.
* After dividing by the observed shift in controls, even the first bounds span one (0.99–1.59×). An intervention comparison among affected survivors and a comparison of genotype gaps are different estimands.
* A stronger observation needs no survival model. Every H mutant exceeds every H control for Sln and each pump ratio. Even the smallest observed Sln value among the five H mutants exceeds the largest H control by about 2.26×. These are observed extremes. Unsampled animals could change them.

Trimming can illustrate what observed outcomes could accommodate. It gives no confidence interval and cannot recover outcomes after death. [Plan](survival-plan.md) · [Plot coordinates](results/survival_read.csv) · [Bounds](results/survival_bounds.csv) · [Tipping fractions](results/survival_threshold.csv)

## D4 · Change the way the gene list is chosen

Across all **25,944 probes**, the mean squared genotype gap is 0.130 on N and 0.142 on H. The variance-corrected figures are 0.087 and 0.084. The corrected squared change in the gap vector is negative, a warning that these estimates have limited precision. We found a physical design feature. Raw barcodes group the arrays on five slides, four with one member per condition and one without a high-fat control. Using only pairs of **different** slides to estimate squared genotype separation gives **0.100 and 0.099**. With complete slides alone, 106/256 within-slide diet relabelings produce at least as much shrinkage. This is a sharp-null diagnostic with unverified exchangeability.

On each of four complete slides in turn, we hid all four samples. We selected the 836 largest absolute normal-chow genotype differences on the three other slides and assigned their signs. This emulates selection pressure without recreating the authors' statistical test. The average signed gap seemed to shrink by **0.324 log₂ units** on the selection slides but by **0.083** on the slides left out. The four splits share training data. A few large signals or a global pattern could be real even with these unstable summaries. [Plan](diet-plan.md) · [Slide map](results/diet_blocks.csv) · [Block results](results/diet_block_distances.csv) · [Held-out scores](results/diet_holdout.csv)

## D5 · Bring in a direction from another experiment

We fixed weights using the 52-week mutant-minus-WT log₂ changes in [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), then scored all 19 arrays. For 10,646 shared genes, each weight divided by the sum of absolute weights, the signed gaps are **0.327 and 0.338**. The score orders all 25 N and all 20 H cross-genotype pairs. Without Sln, gaps are **0.323 and 0.334**. The 100 largest weights yield **1.316 and 1.314**. The study shift in age, muscle and platform makes this an informative transfer. Neither 45 pairs nor thousands of genes constitute independent animals.

A secondary result deserves restraint. Along the ASO-minus-untreated direction, the genotype gap is more negative on H (−0.192 vs −0.156). All four complete slides have the same sign of change. After removing projections on the treatment midpoint versus WT, the separate receptor knockout and a common shift, the difference stays near −0.036. Its sign persists in all 1,024 training-set omissions and all 36 splits retaining two mice per affected group. These combinations reuse the same animals. Several other directions and subsets were inspected. There is **no joint intervention arm** and no basis here to predict antagonism or benefit.

These scores respond to other injuries. In the pre-existing panel, SCA1, R6/2 and acute muscle injury also point toward the learned disease pattern and away from the learned treatment direction. Cancer-associated wasting differs. An expression shift along this direction alone does not establish an SBMA-specific mechanism. A useful replication would use a second independent dataset with controls on both regimens and outcomes recorded in the same animals. [Prediction](block-plan.md) · [Scores](results/diet_transfer.csv) · [Further checks](direction-plan.md) · [Alternative directions](results/diet_directions.csv) · [Omissions](results/diet_training.csv) · [Other models](results/direction_panel.csv)
