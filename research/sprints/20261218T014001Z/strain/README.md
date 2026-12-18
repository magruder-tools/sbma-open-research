# Mouse strain markers raise a second question about the quadriceps controls

**X10a–f and X11a–d · 18 December 2026 UTC · AI-assisted, preliminary.** [Prediction and failed calibration](forecast.md) · [Expression](expression.md) · [Muscle traces](trace.md) · [Reciprocal test](reciprocal.md) · [Prediction tests](predict.md) · [Spatial check](spatial.md) · [Reporter pairs](reporter.md) · [Earlier prediction](mixed.md) · [Methods and replay](methods.md)

**Before choosing SBMA targets from the 674-gene recovery list, verify the source of the RNA used for Fig. 7.** All 12 [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) sample descriptions specify C57BL/6 quadriceps. At hundreds of **the same positions** in expressed mouse genes, the four nominal wild-type libraries overwhelmingly show an alternative mouse strain's base. The other eight libraries overwhelmingly show the C57BL/6 reference base. This is hard to explain by disease changing how much a muscle gene is expressed.

The starting evidence was a [large difference in muscle RNA](../muscle/M05.md), a [neural culture expression pattern](../comparator/cells.md) and [unexpected androgen receptor reads](../archive-check/). These are reanalyses of one experiment. The sequence comparison tests a different explanation using the same public material. It cannot establish sample identity, where any discrepancy occurred or what the investigators knew. The [paper’s other outcomes](../function/) need their own evaluation.

## X10 · How much changes when the position is held fixed?

The [original report](https://doi.org/10.1038/s41467-023-36186-9) and sample records [GSM5813936](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5813936) through [GSM5813947](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5813947) define W as wild type, D as AR100Q saline and T as AR100Q treated. We used positions where the A/J mouse strain differs from the C57BL/6 reference. A/J was chosen because of the ancestry of [neural lines implicated in the first expression comparisons](../muscle/M08.md#the-strongest-remaining-objection). Other strains can carry either base.

| Mean A/J base fraction | W, four libraries | D, three | T, five |
|---|---:|---:|---:|
| R1, 708 shared positions in 481 genes | **93.82%** | 0.95% | 0.36% |
| R1, equal weight per gene | 93.22% | 0.73% | 0.49% |
| R1, just 17 positions covered in all 12 libraries | 90.70% | 0% | 0.17% |
| Later R2, 633 shared positions in 426 genes | **90.43%** | 0.685% | 0.263% |
| Later R2, just 12 positions covered in all 12 | 92.92% | 0% | 0% |

**Observed at 05:16–05:17 and 05:25.** Combine base counts across a group within each position, then average positions equally. Across the 17 common positions the individual W values span 88.5–92.8%, versus 0–0.84% in D or T. At the 708 shared positions, W exceeds both D and T on every autosome. The later check uses fragments 200,001–300,000, disjoint from the first 100,000. It does not add biological replicates. [Group means](results/shared.csv) · [Individual coverage](results/shared_run.csv) · [By chromosome](results/shared_chr.csv)

**A calibration that initially failed.** At 05:14, two A/J quadriceps samples in [a diet study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260764) scored only 73.8% and 88.1%. One C57BL/6J sample scored 12%. The prediction was ≥90% and ≤5%, respectively. Greater depth did not resolve it. In an external [tissue atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132040) we identified genes with at least fourfold greater expression in limb muscle or liver than in any other tissue. All four libraries favored their stated strain at over 99.5% in the muscle subset. In the liver subset, the two A/J libraries instead scored 18.2% and 19.0%, one C57BL/6J library 93.1%, and the fourth had too few positions. The reversal persisted in later reads. Mixture, strain-dependent expression and technical errors merit checks. Tissue enrichment is an imperfect indicator of origin. [All subsets](results/tissues.csv) · [Depth and quality](results/quality.csv)

**Other benchmarks.** One hippocampal library per founder strain in [GSE278035](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278035) gave 99.83% for A/J, 0.23% for C57BL/6J and 46.4–56.6% across six others. Twelve libraries from [two other AR100Q studies](../muscle/M05.md#m05a--conflicting-treatment-and-muscle-labels) gave ≤0.11%. These fractions describe RNA at selected sites. They do not estimate DNA ancestry, tissue proportions or the fraction of cells affected. [All libraries](results/libraries.csv)

## X10f and X11a · Can a chromosome pattern predict a match in another study?

**A prediction made in stages.** W appeared heterogeneous on chromosomes 6, 10, 13, 14, 17 and 18. At 05:17 we predicted that those would again be the lowest six in other reads, with 14 lowest. They were. Among later W positions with at least five base observations, both bases appeared at 60/79 on these six chromosomes versus 2/263 elsewhere. At ten observations the figures were 11/11 and 2/59. Simple uniform low-level mixing does not readily explain this concentration. [Depth denominators](results/depth.csv)

[Prakasam et al., Figs. 2 and 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig2) used MN1 cells for separate experiments. A [TDP-43 study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111775) provided a direct reference. Its two GFP control total-RNA records describe hybrid cells derived from mouse spinal motor neurons and neuroblastoma. Before examining the reads, we [specified three tests](forecast.md). The first prefixes were too sparse. We kept the tests and read all **19,934,160** sequences in [SRR6829626](https://www.ncbi.nlm.nih.gov/sra/SRR6829626) and [SRR6829632](https://www.ncbi.nlm.nih.gov/sra/SRR6829632).

![Mean A/J-like fractions on all 19 chromosomes. W and the MN1 reference share six low chromosomes. In chromosome 14 they differ by 46 percentage points.](results/chromosomes.svg)

| Prediction at 05:18 | Result at 05:32, original 31-base window |
|---|---|
| MN1 ≥75% overall, primary neurons ≤5% | Met. 94.35% over 1,681 positions and 0/21 in two primary neuron prefixes. The latter are sparse. |
| At least four of the same six low chromosomes | Met. All six pooled. One date has five definite matches plus a tie, the other six. |
| Smaller RMS difference to W than either other line, Pearson r ≥0.65 | **Partly met.** RMS 0.142 versus 0.182 for NSC-34 and 0.198 for Neuro2a. The correlation **missed** at 0.622. Separately 0.489 and 0.636. |

**X11b.** In the [separate expression test](expression.md), the two MN1 controls also rank first among 31 comparison profiles, including after excluding previously examined markers. The full panel and its limitations matter. Neural cultures share lineage and proliferative programs. A high correlation alone cannot identify a cell line.

**X11c, 05:34.** At 818 positions shared with MN1, the chromosome correlation was 0.633. Giving each gene equal weight gave 0.619. Dropping each of 600 genes in turn gave 0.587–0.669 and never changed the six. In 2,000 technical resamplings with one base per group per shared position, the same six stayed lowest throughout. The gaps on chromosomes 13 and 14 persisted in opposite directions. Within the six chromosomes, after subtracting each chromosome's mean, the correlation between positions was just 0.181 and **−0.012** with later W reads. The fine pattern fails to replicate. [Resampling](results/one_vote.csv) · [Gene sensitivity](results/balance.csv) · [Residual correlations](results/residual.csv)

**X11d, 05:35.** Using later W, NSC-34 and Neuro2a reads, the full MN1 reference remained closest, with RMS 0.164 versus 0.209 and 0.219. Its all-position correlation fell to 0.571. Restricting to 801 shared positions raised it to 0.800. Shortening the sequence window raises coverage and the incidence of other bases. In the first block with full MN1, 23- and 21-base comparisons yield 0.772 and 0.787. These sensitivities cannot replace the missed threshold. [All choices, including sparse prefixes](results/compare.csv) · [Chromosome estimates](results/chromosomes.csv)

## What a researcher can decide

**Current impact 7/10 for the discrepancy, shared across M05–06, X01–04 and X10.** High confidence that the RNA differs unexpectedly at known strain markers. Moderate confidence in related background and low confidence in any particular source. X11a and X11b add support at **6/10** each. X11c **5/10** and X11d **4/10** limit the inference. X10d is a **4/10** caution about the references. These ratings do not add together. **Potential 8/10** only if independent source verification materially changes target selection.

A different mouse background, a related cell line, hybrid chromosome loss, a technical mixture or an archive or annotation error remain possible. Allele-specific transcription, copy number and alignment ambiguity can alter proportions. The RNA cannot determine whether the same problem affects every laboratory assay. The critical missing item is a **source-to-library key** tied to independent tissue and genotype evidence for every group, with the exact samples used for the Fig. 7 contrast. Verify it before interpreting the [change from 273 to 17 directional recoveries](../comparator/) or assigning any molecular effect to treatment. No conclusion about intent or clinical benefit follows.
