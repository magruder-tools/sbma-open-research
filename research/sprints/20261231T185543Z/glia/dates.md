# Three scan dates change what the early mouse comparison can tell us

**An archive check for researchers reusing the SBMA spinal cord arrays.** In [GSE39865](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39865), every short-repeat control at 7–9 weeks was scanned on a day with **no** expanded-repeat mouse of any age. Standard adjustment for scan day appears possible. Its entire early estimate depends on two individual chips that connect the groups. The same problem spares certain later comparisons. This affects how confidently we can date the onset of a molecular change.

**Revision to our [earlier assessment of Uts2](../../20261229T205741Z/neurons/mouse.md)** · I would retain the later spinal cord finding and downgrade evidence from these arrays that it was already increased before onset. I would also use a second assay to date the onset of the six synaptic and ion-channel changes. This audit concerns one set of arrays. The [nuclear RNA](README.md), [functional imaging](ancillary.md), [myelin measurements](myelin.md), independent sequencing, cellular work and human tissues require their own evaluation.

## Evidence in the raw files

These are DAT image timestamps within the raw intensity files. Two parsers agreed on all 21 records and on the file identities. All reported the same scanner identifier. The dates could be proxies for biological sampling, material, preparation, timing, hybridization or technical factors. They do not establish dates of tissue collection, sample quality or cause.

| Scan date | 7–9 wk 24Q | 7–9 wk 97Q | 10–12 wk 24Q | 10–12 wk 97Q | 13–15 wk 24Q | 13–15 wk 97Q | WT pools |
|---|---:|---:|---:|---:|---:|---:|---:|
| 21 Dec 2004 | 0 | 1 | 0 | 0 | 2 | 3 | 0 |
| 6 Jan 2005 | 0 | 2 | 3 | 3 | 0 | 0 | 1 |
| 28 Jan 2005 | 3 | 0 | 0 | 0 | 1 | 0 | 2 |

Why look at the dates? Among 964 genes with two measured regions at least 3,000 bases apart on a shared reference transcript, **all six** chips from 28 January had the lowest average signal far from the 3′ end relative to signal near that end. This included both wild-type pools and the 13–15 week control. The pattern emerged while investigating differences between probes. This is a selected diagnostic on 21 chips. Treating the 964 genes as replicates would greatly exaggerate the evidence.

[Headers and accessions](results/scan_dates.csv) · [Per-chip position scores](results/position_libraries.csv) · [What we knew before fitting the model](date-plan.md)

## Why adjustment does so little to settle the early question

For each log₂ signal, fit six condition means (each age and genotype) plus two scan-date offsets to the 18 transgenic arrays. There are eight occupied combinations of date and condition and eight independent coefficients. The model fits their eight means exactly. The design has no independent check on whether the date effects transfer across conditions. Including one wild-type pool at each age would add a new group for each observation.

At 7–9 weeks the resulting 97Q minus 24Q estimate equals the sum of two differences.

1. Take the **one** 97Q mouse on 21 December minus the average of the three 24Q mice on 28 January.
2. Add the **one** 13–15 week 24Q mouse on 28 January minus the average of its two age-matched 24Q counterparts on 21 December.

The two 7–9 week 97Q mice scanned on 6 January get exactly zero direct weight for this contrast, conditional on the transformed data. They can still affect normalization. Remove either singleton (GSM980520 or GSM980519) and the adjusted early contrast cannot be estimated. Under equal, independent errors, the standard deviation of this estimate is **2.06 times** that of the three-versus-three comparison ignoring date. This is a property of the weights, not an estimated standard error for these data.

For Uts2 the two terms correspond to ratios of 1.622 and 0.832. Their product is 1.35. The unadjusted comparison gives 3.70. **Neither number identifies the biological effect without extra assumptions.** At 10–12 and 13–15 weeks the adjusted estimates are exactly the directly observed comparisons on a common scan day. Within each later comparison, the 97Q group was scanned before the 24Q group, so even these are open to run-order effects.

[Per-chip weights](results/scan_weights.csv) · [Omission checks](results/scan_omissions.csv) · [Precision calculations](results/scan_design.csv) · [Two terms by readout](results/date_bridge.csv)

## Which observations to carry forward

Each number is a ratio of geometric means, expanded / short repeat. The third and fourth numerical columns use animals scanned on the same day. Different ages represent different animals. Expression uses a common probe-level normalization and only the probes assigned to one gene by exact sequence matching, with a minimum signal detection rule. A gene with multiple eligible probe sets contributes its median log signal. Panels average those log signals. Values around 1 indicate little difference.

| RNA measurement | 7–9 wk, all | 7–9 wk, additive assumption | 10–12 wk, 3 vs 3 | 13–15 wk, 3 vs 2 |
|---|---:|---:|---:|---:|
| Uts2 | 3.70 | 1.35 | **2.69** | **4.53** |
| Calca | 1.52 | 0.93 | **2.35** | **3.61** |
| Calcb | 1.56 | 1.51 | **1.58** | **2.71** |
| Vip | 1.62 | 1.29 | **1.61** | **2.54** |
| Four together | 1.94 | 1.25 | 2.00 | 3.26 |
| Mid1 | 0.23 | 0.09 | **5.75** | 1.16 |
| Six genes from Supplementary Fig. 10 | 1.061 | 1.014 | 1.014 | 1.042 |
| Same six, using likely displayed probe sets | 1.203 | 1.178 | 1.004 | 1.049 |
| 171 neuronal reference genes | 1.052 | 1.130 | 0.989 | 1.045 |
| 64 myelin reference genes | 0.897 | 0.917 | 0.962 | 0.935 |
| Far / near position ratio, 964 genes | 1.138 | 1.050 | 0.9995 | 1.004 |

**A durable observation in these data.** For each of the four peptide genes and at both later ages, every 97Q signal exceeded every same-day 24Q signal. For Uts2, omitting one per group in all combinations gives 1.98–3.63× at 10–12 weeks and 3.09–6.50× at 13–15 weeks. The direction is also evident using all constituent probes or the submitted summaries. Each of the four has one eligible probe set. A fifth candidate, Ucn, had only 6/18 transgenic detection calls and was excluded. The aggregate called neuropeptide5 in the tables records four passing genes. These candidates follow published work and prior data inspection. This analysis identifies neither an independent replication nor a mechanism. A gene signal alone cannot establish which peptide isoform is produced, whether it is released or whether it helps or harms.

**A second observation.** The six-gene result depends on which probe sets represent the genes even under the date assumption. Retaining the likely displayed probes leaves a positive estimate. Combining eligible measurements diminishes it. This is a reason to separate evidence about specific transcript regions from evidence about whole genes. The myelin average stays below one, although individual comparisons include overlap.

[Three measurement methods, all ages and omission ranges](results/date_contrasts.csv) · [Individual probe sets and detection](results/date_extra_probes.csv) · [Reconstruction of two published panels](results/date_reuse.csv)

## Where the qualification belongs

- **[2012, PMID 23023499](https://doi.org/10.1038/nm.2932)** is the study linked by GEO. The late Calca signal is compatible with the published CGRP work. The design issue concerns time of emergence in this transcriptome.
- **[2022, PMID 35821212](https://doi.org/10.1038/s41419-022-05001-6)** names GSE39865. Supplementary Table 1 places Mid1 at **10–12 weeks** with logFC 2.49 and FDR 0.050 as printed. It gives no probe ID. Set 1438239_at yields a similar log₂ ratio of 2.52 on 10 assigned probes out of 11. All nine pairwise directions are positive. Detection in 10 of 18 transgenic chips and the lack of a second qualifying set limit confidence. Several other rows in this small published table are at 7–9 weeks. Do not extend the early date problem to the later Mid1 comparison.
- **[2025, PMID 40548375](https://doi.org/10.1172/jci.insight.182123)** references the earlier study in its Supplementary Fig. 10 analysis. The reconstructed plots closely identify these measurements. The precise probe choices are inferred. The separate six-week nuclear study used another assay and design.
- **[2026, PMID 41896536](https://doi.org/10.1038/s41467-026-70244-2)** explicitly reuses GSE39865. For Grin1 and Gria1 in Supplementary Fig. 8g,h, 1437968_at and 1435239_at reproduce 24 source-data values to within 0.0018 after normalization to the arithmetic 24Q mean. They yield 97Q means of approximately 1.148 and 1.050 at 7–9 weeks, then 1.018 and 0.907 at 10–12 weeks. Other neonatal, treatment, protein and tissue measurements have separate support. A 30-gene list in Supplementary Fig. 8b is included in the tables as an exploratory transfer check. It does not reproduce the paper’s pathway test.

**Most useful missing information.** Obtain the original preparation order, quality metrics and any independent, date-balanced early specimen measurements. If the older experiment is reanalyzed again, give the counts by day, the direct later comparisons and the exact probe identities. For testing peptide biology, the later signal is a more secure starting point. Determining when the signal begins, which cells change and whether the shift reflects a broader response to injury are distinct problems.

[Source files and checksums](sources.tsv) · [Header parsing and linear algebra](scan_dates.py) · [Whole-array summaries](whole_array.py) · [Measurement and publication comparisons](scan_estimates.py)
