# Does axon size account for the myelin finding?

**The central difference shrinks when we compare axons of similar size.** In 13-week AR-97Q mice, matching axons by inner area reduced the central spinal cord difference in g-ratio from 0.059 to 0.036. The ventral root difference stayed near 0.088. In each region every comparison of a labeled AR-97Q sample with a labeled control gave a higher mean g-ratio after matching. The multiple comparisons reuse the same few samples.

The g-ratio is axon diameter divided by total fiber diameter, including the myelin sheath. A higher value indicates a thinner sheath *relative to the axon*. Axons of different sizes can have different ratios even for the same absolute sheath thickness. The [original study](https://doi.org/10.1172/jci.insight.182123) reports elevated ratios in both regions. I asked whether the distribution of axon sizes, uneven sampling and the choice of matches can explain the results.

## The two regions tell different stories

I reconstructed all four published histograms from the 1,211 measurements in Supplementary Figure 8. Within each region the workbook has three sample labels per arm. I compared each control label with each disease-model label, choosing as many distinct fiber pairs as possible with the larger area at most 1.10 times the smaller. Among such selections, minimize total absolute log area difference. Give each of the nine sample comparisons equal weight. A fiber can appear in several sample comparisons, once in any single comparison.

| L5 tissue | Central spinal cord | Ventral root |
|---|---:|---:|
| Total fibers available, WT / AR-97Q | 333 / 287 | 284 / 307 |
| Matched pairs per sample comparison | 59 to 96 | 46 to 88 |
| G-ratio difference before matching | +0.0591 | +0.0876 |
| Difference after matching | **+0.0356** | **+0.0877** |
| Range across the nine comparisons | +0.0154 to +0.0596 | +0.0327 to +0.1616 |
| Average after omitting any one label per arm | +0.0218 to +0.0457 | +0.0491 to +0.1147 |
| Possible average across all maximum-size selections | +0.0226 to +0.0498 | +0.0731 to +0.1013 |

The last row discards the preference for the closest matches. Instead, choose eligible fibers to make the average difference as small or as large as possible while matching the maximum possible number. Even the smallest difference in any individual sample comparison stays positive under this 10% area rule. The bounds cover selection among these measured fibers. They do not quantify uncertainty across mice.

**Is the gap larger in smaller fibers?** Divide the pooled inner areas in each region into five bands. For each band give equal weight to each sample label. The average central differences from smallest to largest are 0.087, 0.047, 0.038, 0.022 and 0.021. In the root they are 0.123, 0.090, 0.082, 0.076 and 0.077. These are exploratory. The apparent size gradient can arise in part from the ratio itself. In a circular approximation with matched radii the central gap in *absolute* sheath thickness varies less consistently with size. The implied mean ratios of sheath thickness across matched groups are about 0.85 centrally and 0.68 in the root. Neither estimate is a measurement in micrometers.

## What could weaken this result?

- **Scale and sampling.** The workbook gives inner area without an explicit unit in these tables. Matching assumes a common scale within each site. Deliberately multiplying all AR-97Q areas by 1.25 before matching gives a central difference of 0.021 and root difference of 0.070. A factor of 1.5 reduces them to 0.004 and 0.057. These are hypothetical changes to the matching variable. There is no evidence that such a calibration error occurred. Actual image calibration, field selection and segmentation would be useful to check. Errors in inner boundary placement can affect both g-ratio and area.
- **Sample identities.** The caption lists three mice per group. The central tissue label is anterior horn in the caption and anterior columns in the methods. Some sample names share prefixes. Some numbering restarts without a new label or continues into a new one. Grouping by prefix, by numbering resets, or without labels preserves both mean directions. Block identity cannot be equated confidently to animal identity. Treating 1,211 fibers as independent animals would give spurious precision.
- **What a higher ratio means.** A cross-sectional comparison of remaining fibers cannot distinguish loss of particular axon types, axon swelling, impaired development, loss of myelin or a response to axonal disease. Matching changes the population being compared. The 40% reduction in the central difference is a sensitivity result, not an estimate of the fraction caused by axon caliber. These are late measurements. They do not test what drove earlier changes in calcium activity.

## Why the anatomical distinction matters

Peripheral root myelin outside the [central transition](https://pubmed.ncbi.nlm.nih.gov/6613534/) is normally formed by Schwann cells. Spinal cord myelin is formed by oligodendrocytes. The ventral root signal makes the precise location of the section relative to that transition worth establishing. If the effect extends well into the peripheral root, a mechanism limited to oligodendrocytes would need to explain why it also tracks the axon into a compartment with a different myelinating cell.

Historical human evidence gives reasons to separate level, tract, fiber type and outcome. [Sobue et al., 1981](https://pubmed.ncbi.nlm.nih.gov/6891550/) described selective fiber loss in motor roots in a pre-genetic-era series. [Li et al., 1995](https://pubmed.ncbi.nlm.nih.gov/7870107/) found sensory axonopathy and a size shift. [Guidetti et al., 1996](https://pubmed.ncbi.nlm.nih.gov/8867070/) reported changes consistent with secondary demyelination in two sensory nerve biopsies. [Terao et al., 1997](https://pubmed.ncbi.nlm.nih.gov/9006650/) reported preserved lateral corticospinal tract fiber density at T7 alongside neuronal loss in the L4 ventral horn. These studies address different anatomical and pathological questions. None replicates the mouse g-ratio analysis.

**Most useful next records.** Obtain the block-to-mouse mapping, original image calibration, root location and paired tissue sites before using the cross-region contrast to prioritize one cell type. If a change is detectable along the same axon on both sides of the transition, that would direct attention to axon–glia coupling and axon selection. A regional difference on identical calibrated measurements would help localize the next question.

[Study overview](README.md) · [Methods and checks](myelin-methods.md) · [Pre-analysis questions](independent-plan.md) · [Matched means](results/fiber_summary.csv) · [Full sensitivity analysis](results/fiber_stress.csv)
