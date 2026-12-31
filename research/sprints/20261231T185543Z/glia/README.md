# A real RNA pattern with an unresolved cellular origin

**Exploratory reanalysis of 70,046 spinal cord nuclei in an SBMA mouse model.** The most striking pattern reported in oligodendrocytes, which support nerve fibers and make myelin, also appears in other non-neuronal cell groups from the same tubes. A change shared among glia, an RNA sampling effect and a mixture of both remain plausible. This matters when choosing which proposed signaling mechanism to pursue.

**Follow-up** · [Spinal cord array scan dates](dates.md) · [Axon size and myelin](myelin.md) · [Imaging, tissue and cell-line tests](ancillary.md) · [Independent references and the test using immune cells](origins.md) · [Technical audit](reference-methods.md)

[Iida et al., 2025](https://doi.org/10.1172/jci.insight.182123) reported that genes related to synapses and ion channels rise early and fall late in spinal cord oligodendrocytes in AR-97Q mice. The paper also presents cell-model, protein, imaging and human tissue evidence. The present analysis starts by asking what the nuclear RNA itself establishes. In each of eight libraries, the authors pooled tissue from four mice before separating nuclei. This gives one pool per genotype and age. The results below describe those pools. They do not estimate how much mice vary.

## The result reproduces under a different definition of a cell

Reclassifying cells using independent marker rules yielded 3,103 likely oligodendrocyte nuclei in the six-week AR-97Q library and 3,958 in wild type. Figure 1C reports 3,312 and 4,074. For the 671 unambiguously matched six-week genes selected by the authors, all 671 directions agree. The estimated changes rank almost identically with their workbook using a comparable normalization (Spearman 0.994). This is agreement on the same data.

**Where else does the pattern appear?** Take the published 20 strongest increases in oligodendrocytes at six weeks. Track the same 20 genes across age and cell type. A value of +1 means twice the RNA abundance per unit of measured RNA. A value of −1 means half. Each entry is the median of the 20 log₂ ratios, with equal weight per nucleus within a gate.

| Cell group | 3 weeks | 6 weeks | 9 weeks | 13 weeks |
|---|---:|---:|---:|---:|
| Oligodendrocytes | +0.28 | +0.90 | +0.42 | −0.59 |
| Oligodendrocytes balanced on depth and cell features | −0.17 | +0.76 | +0.24 | −0.82 |
| Astrocytes | +0.19 | +0.68 | +0.33 | −0.46 |
| Immune marker group | +0.17 | +0.82 | +0.38 | −0.65 |
| Neurons | +0.01 | −0.16 | −0.03 | −0.11 |

The six-week oligodendrocyte column is selected for large increases. Other groups were defined without those 20 genes. In the immune marker group, 20 of 20 went up at week six and all 20 went down at week 13. Giving more weight to nuclei with more captured RNA yields 18 of 20 up and 20 of 20 down. The six-week immune groups are small (83 and 231 nuclei) and share the same pools. All 20 rise at six weeks even among oligodendrocytes with no detected RNA from the ten neuron markers used in the first classification. This rules out a simple requirement for those particular markers. It cannot exclude low-level background RNA.

At three weeks the direction is fragile. Median detected RNA counts after quality filtering were 1,791 in AR-97Q versus 2,904 in controls. After balancing depth, complexity, myelin fraction and selected marker counts, just four of 20 increase in the oligodendrocyte group. Matching can also select different biological subsets. Early timing deserves particular caution.

## Gene length and the late reversal

**18 of the top 20** at six weeks span over 500 kilobases, with a median span of 1.10 million bases. Among the top 100, 76 exceed that threshold, versus 6 of 98 matched genes at the bottom. Among 202 other expressed long protein-coding genes, the median change was +0.50 at six weeks. At 13 weeks the corresponding median among 203 genes was −0.30. A broad length-related pattern makes a pathway label less informative on its own. The published counts do not specify how many reads came from introns.

Seven of the eight quality-control counts match Supplementary Figure 1C exactly. For the 13-week control, the same filters give 9,638 nuclei where the supplement lists 8,326. **Could the difference of 1,312 explain the reversal?** With the cell classification fixed, even assigning all 1,312 exclusions to control oligodendrocytes and removing the most extreme values leaves the combined 20-gene signal lower at 13 weeks (log₂ ratio between −0.744 and −0.319). This is a bound on the sum of the 20, distinct from the table’s median. The sign of Cntnap2 and Nrxn3 also survives. The individual signs of Asic2, Fam155a and Grip1 can change in this extreme scenario. All five signs survive arbitrary removal of the proportional share, 610 nuclei. This sensitivity check does not reconstruct the authors’ actual exclusions or allow reassignment after reclustering.

[Study plan](plan.md) · [Follow-up questions prompted by the first results](specificity-plan.md) · [Methods and reproducible code](methods.md) · [Source records](sources.tsv) · [Gene-level estimates](results/candidates.csv) · [Other cell groups](results/profiles.csv) · [Exclusion bounds](results/exclusions.csv)

[Gene sets for reuse across spinal cord studies](results/cord_reference_genes.csv) are generated by [marker_sets.py](marker_sets.py) after the primary analysis. Pass the same source, cache and results directories used with the [panel definitions](cord_panels.py).
