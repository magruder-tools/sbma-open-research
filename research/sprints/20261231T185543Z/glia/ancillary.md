# What survives when we set the nuclear RNA aside?

**The imaging is worth following up.** Protein staining in mouse spinal cord and calcium recordings in mouse cortex both show differences after accounting for how observations are grouped. The case for a particular signaling gene causing the changes is much weaker. The measurements below come from [Iida et al., 2025](https://doi.org/10.1172/jci.insight.182123). I used their source workbook and sequenced cell-line data to test how much the conclusions depend on weighting, sample selection and choice of comparison.

[What prompted the test](origins.md) · [Methods and replication](cell-methods.md) · [Study overview](README.md)

## 1. How much could missing mouse identifiers matter?

The spinal cord images in Supplementary Figures 20 and 21 are the most direct challenge to an explanation based solely on the way RNA was collected. The authors report three animals per group. They provide 31 to 48 fluorescence values per group, with no mapping from measurements to mice on those sheets. Treating all these values as independent animals would overstate precision.

**A way around part of the problem.** Give each mouse equal weight. Allow the mouse with the most observations to supply up to three times as many as the mouse with the fewest, within each arm. Now choose the most unfavorable grouping of *all* the measurements, separately in each arm. Even then, all four directions hold. The magnitude is less secure, especially for Asic2 at six weeks.

| Protein | Age | Readings, WT / 97Q | Ratio from all readings | Possible equal-mouse ratios with ≤3× imbalance | First imbalance allowing a tie or reversal |
|---|---:|---:|---:|---:|---:|
| Asic2 | 6 weeks | 39 / 44 | 1.26 | 1.013 to 1.54 | 3.29× |
| Fam155a | 6 weeks | 31 / 32 | 1.55 | 1.22 to 2.00 | 8.00× |
| Asic2 | 13 weeks | 48 / 44 | 0.60 | 0.47 to 0.76 | 10.00× |
| Fam155a | 13 weeks | 41 / 36 | 0.63 | 0.45 to 0.88 | 4.83× |

Ratios are AR-97Q divided by wild type. The threefold limit is an illustrative sensitivity scenario. The first imbalance is calculated over every attainable limit. With no limit, all four could reverse. These are bounds for the observed values, **not confidence intervals**. They assume three represented mice per arm. They cannot test antibody specificity, assignment to an oligodendrocyte, selection of fields, intensity scaling or differences between animals outside this study. [All bounds](results/microscopy_bounds.csv)

**Whole cord gives a consistent time pattern.** Comparing different mice at six and 13 weeks, Asic2 RNA ratios were 1.29 then 0.86 and protein ratios 1.29 then 0.82. Fam155a RNA ratios were 1.26 then 0.80 and protein ratios 1.73 then 0.68. In all eight panels the two groups of three were completely separated in the reported direction. Assays can share samples and denominators. With only three per arm, even perfect separation yields a minimum two-sided permutation probability of 0.10 for a difference of means. This is descriptive evidence in one model.

**Cell state and cell number can move differently.** At six weeks, spinal Sox10 protein was 1.39× and the measure of Sox10-positive cells 1.08×. Apc was 3.55× and 1.14× respectively. By 13 weeks those pairs were 0.49× and 0.59× for Sox10, 0.45× and 0.39× for Apc. Mog protein was 0.97× at 13 weeks. A cell-marker protein is a poor stand-in for an exact count. A shift in abundance, maturation, expression per cell or a mixture remains possible. [Source summaries](results/orthogonal_assays.csv)

## 2. The cortical calcium difference survives a mouse-level check

In the nine-week recordings, I matched the event count and integrated fluorescence of every listed process and reproduced all ten mouse means. The mouse is the experimental unit. Five mice per arm contributed to this comparison.

| Outcome per process, averaged first within mouse | Wild type | AR-97Q | Ratio | Ratio after dropping any one mouse in each arm |
|---|---:|---:|---:|---:|
| Calcium events | 6.89 | 12.63 | **1.83** | 1.53 to 2.22 |
| Total area under the curve | 118.92 | 464.90 | **3.91** | 2.61 to 5.51 |

The disease-model mouse had the higher mean in 24 of the 25 cross-group pairs for events and 25 of 25 for area. Those pairs reuse mice. Weighting cells equally within each mouse gives ratios of 2.03 and 4.62. The caption reports 107 processes in 24 disease-model cells. The workbook gives 108 in 25. Each of the three possible single-cell exclusions that fits both totals gives ratios near 1.84 and 3.9. The wild-type counts match at 69 processes in 20 cells.

**Limits matter here too.** Replacing within-mouse means with medians weakens separation. All listed processes have at least one event. These data cannot estimate what fraction of all processes were active. Dividing total area by total events within mouse gives a ratio of 1.79 with more overlap between groups. That quantity mixes duration and intensity. The strongest case is for a higher mean event count and total activity in the listed processes. The recordings are from **cortex**, the RNA is from **spinal cord**, and calcium activity alone does not identify a channel or establish harm. [Animal means](results/mouse_means.csv) · [Robustness](results/mouse_calcium.csv) · [Caption check](results/caption_sensitivity.csv)

## 3. Does the cell line reproduce the early nuclear signature?

The authors found better agreement at early than late ages. I recover that relative pattern. I also asked how many signs would agree if the two lists kept their shares of increases and decreases but had unrelated gene identities. At every age the reconstructed agreement falls below that simple benchmark.

| Age | Published agreeing / common | Reconstruction by sign | Observed agreement | Expected from shares of increases | Rank correlation across 9,293 fixed genes |
|---|---:|---:|---:|---:|---:|
| 3 weeks | 218 / 454 | 218 / 455 | 47.9% | 48.6% | +0.004 |
| 6 weeks | 237 / 526 | 236 / 527 | 44.8% | 49.4% | −0.054 |
| 9 weeks | 312 / 624 | 334 / 664 | 50.3% | 51.6% | +0.016 |
| 13 weeks | 453 / 1,215 | 451 / 1,213 | 37.2% | 45.5% | −0.119 |

The reconstruction uses the Figure 6A nuclear genes passing the reported thresholds and all cell-line estimates matched by exact name. Supplementary Figure 28A and Figure 6A have different starting totals. I could not reproduce the exact selection rule. At six weeks, imposing adjusted P < 0.05 and |log₂ change| > 0.1 in **both** sources leaves 61 genes, with 3 jointly up and 26 jointly down. A separate comparison across the same well-detected genes at each age uses the independent nuclear classifications, without selecting significant genes. Genes are correlated. These comparisons describe global similarity. Smaller shared programs could be missed. [Rule-by-rule counts](results/model_overlap.csv) · [Agreement](results/agreement.csv)

**Individual candidates.** Only eight of the 20 strongest nuclear increases are in the supplied cell-line table. Three estimates point up. Among the featured genes, Grip1 and Cntnap2 have estimated ratios of 1.18 and 1.14, with nominal P of 0.18 and 0.67. The Cntnap2 direction changes under some library omissions. Asic2, Fam155a and Nrxn3 are missing from the supplied table. All 16,798 included genes have positive counts in all eight libraries. Missing rows are uninformative about absence of expression.

The separate Figure 7H PCR experiment gives ratios of 1.32, 3.07, 4.81 and 1.52 for Asic2, Fam155a, Cntnap2 and Grip1, with three samples per group. The scale difference for Cntnap2 merits checking assay targets, culture batches and the unfiltered count file. The short-repeat group is labeled 17Q in GEO and the cell experiment, 19Q in the expression columns and 24Q in parts of the enrichment description. We cannot determine which labels refer to the same preparation from these files. [Selected estimates](results/cell_selected.csv)

## 4. What comes closest to a mechanism?

**Rat coculture.** When the repeat construct differed in the oligodendrocyte preparation and the neurons were described as intact, the mean number of active objects was 62.7 versus 30.7, and mean correlation was 0.099 versus −0.021. Fam155a and Cntnap2 protein ratios were 1.65 and 1.41 in the mixed culture. Olig2 and NeuN ratios were 0.93 and 0.97. This is a useful perturbation at the cell-population level. There are only three values per arm per outcome. The mixed lysate does not localize each protein, and the intervention changes more than any single proposed mediator.

**Human autopsy.** In spinal cord from three male SBMA cases versus three male disease controls, the reported mean protein ratios were 0.60 for ASIC2 and 0.53 for FAM155A. In the SOX10 panel the ratio was 0.59. Their similar scale makes the cell-composition question important. This comparison does not assume linked individuals across panels or use SOX10 for normalization. It gives no information about early changes in living patients.

**Research decision.** Keep the cellular phenotype high on the list for replication. Give less weight to using nuclear coexpression alone to nominate a specific neuron–glia signaling target. The most useful existing records would be the mouse-to-image key, raw region selection including inactive processes, full cell-line counts with construct and batch labels, and the exact cross-model gene list. An independent study linking localized protein, activity and disease severity in the same region and individual animals could resolve much more than another enrichment calculation.
