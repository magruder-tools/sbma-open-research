# Age and tissue preparation change the urotensin comparison

**29 December 2026.** [Human analysis](README.md) · [Measurement plan](array-plan.md) · [Endocrine follow-up](androgen-plan.md) · [Neonatal source note](p7.md) · [Methods](methods.md)

**The clearest result is high Uts2 in late-stage whole spinal cord in one transgenic mouse model.** [Hirunagi et al., Fig. 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC13031292/#Fig8) already report late peptide-gene increases. We evaluate the assay, age-matched baseline, persistence after AR lowering, limits of a hormone explanation and compatibility across sample preparations. None of these measurements determine whether the peptide participates in damage.

## N5 · Establish the assay, then vary the baseline

[The older array experiment](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39865) comprises 21 spinal-cord arrays. Each of three age bands has three AR-97Q and three nonexpanded AR-24Q transgenic male mice. Wild type is **one pool of three mice per age**. The 2026 paper used these arrays again. Its figure groups wild-type samples and combines the 24Q ages. The accession calls 7–9 weeks before-onset and the paper calls it onset. Use ages.

For Uts2, probe set 1421799_at has 10/11 constituent probes with an exact intended-gene match in mouse reference cDNA and no other exact gene matches. The original detection result was present in all 21 files. We matched all 45,101 rows of the submitted matrix to archived chip-level signals, using six columns to match and the other 15 to check. Chat and Mnx1 were present in only 7 and 8 of the 21 files, so we did not divide the arrays by them. [Mapping](results/mouse_chp_qc.csv) · [Calls](results/mouse_calls.csv) · [Probe audit](results/probe_identity.csv)

| Age | 97Q / age-matched 24Q from deposited signals | Omit one per genotype | Alternative, 10 exact probes | 97Q / same-age WT pool |
|---|---:|---:|---:|---:|
| 7–9 weeks | 2.58× | 1.55–4.22 | 3.70× | 2.30× |
| 10–12 weeks | 2.76× | 1.96–3.48 | 2.69× | 4.88× |
| 13–15 weeks | 4.66× | 3.30–5.73 | 4.82× | 10.34× |

Geometric means of array signals. The alternative starts from raw CEL intensities with background correction, quantile normalization and median polish. All ten exact probes individually point up at each age with and without that background correction. The probes share each sample. They do not represent independent mice. [By age](results/age_matched.csv) · [By probe](results/individual_probe.csv) · [Figure comparison](results/heatmap_check.csv)

The **direction within age** is clearer than the **change with age**. Relative 97Q/24Q separation grows 1.81× from the first to the last age band on the deposited scale, but omission of one from each of four arms gives 0.78–3.69×. The corresponding alternative using the ten exact probes is 1.30×, range 0.62–2.64×. One cannot infer a continuous within-mouse trajectory from the figure. [Age interactions](results/age_shift.csv)

## N6 · Persistent signal after intervention

In [GSE261519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261519) at 13 weeks, each group has three samples. The source-data file for Supplementary Fig. 16a reports seven genes. All 42 values are recovered to about five decimal places by log₂(TPM / mean wild-type TPM). Thus the giant late comparison is not an artifact of a misread fold-change axis. For Uts2 we obtain the following ratios of arithmetic means.

| Measure | 97Q / WT | AR-ASO / 97Q | AR-ASO / WT |
|---|---:|---:|---:|
| RNA-seq TPM | 6.82 | 0.73 | 4.98 |
| TPM divided by B2m in each sample | 6.50 | 0.66 | 4.26 |
| Fig. 8e qPCR normalized to B2m | 8.04 | 0.51 | 4.08 |

The neonatal intervention is described in the paper. Treatment moves the group means lower, and all three treated values remain above all wild-type values on each primary assay. The treated/untreated ratio after one omission per group spans 0.55–1.02 in TPM and 0.36–0.66 for qPCR. The RNA-seq treated samples were submitted in a separate file. Same-mouse linkage across technologies is unresolved. Treat assays as complementary, without counting them as independent replications. The qPCR 13-week Rest4-ASO #2 comparison has a mean ratio of 0.52 to scramble and overlapping individual values. The paper calls this Uts2 result nonsignificant. [Reported qPCR source calculations](results/workbook_qpcr.csv) · [RNA tables](results/bulk_comparisons.csv) · [Cross-check](results/workbook_check.csv)

## N7 · Try to break a simple hormone explanation

Two older endocrine studies are relevant. [Rat motor regions](https://pubmed.ncbi.nlm.nih.gov/12421619/) and [mouse ventral horn](https://pubmed.ncbi.nlm.nih.gov/15837130/) show increased precursor RNA after androgen withdrawal and reversal with replacement. The latter also describes regulation of the related peptide precursor. This suggests ordinary androgen signaling could affect a proposed SBMA marker. It does not supply the effect in neonatal, diseased or human cells.

In [GSE286003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286003), comparing the testosterone-exposed and unexposed neonatal AR-97Q groups, **Uts2 is 0.90× and Uts2b is 1.08×**. Their omission ranges are 0.63–1.35 and 0.99–1.19. The predicted joint decrease fails here. Rest and Ar are lower descriptively, 0.86× and 0.84×, so the arms are not numerically indistinguishable on all markers. Neonatal testosterone exposure is different from adult withdrawal and replacement. No matched hormone-exposed wild-type RNA arm appears in these tables. A WT experiment in the supplement should not be conflated with a fourth transcriptome arm.

In the first series, AR-ASO at day seven is associated with Uts2b 0.64× versus untreated 97Q, all nine cross-arm comparisons lower. It is a **different precursor**. There are many small comparisons. The data do not isolate direct AR transcriptional effects from development, transgene effects, endocrine context, sex, tissue composition or health. [TPM values](results/bulk_samples.csv) · [Labels](results/bulk_map.csv)

## N8 · A conflicting measurement at eight weeks

[GSE306468](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306468) provides a single filtered nuclear library per genotype, each pooling three mice. We summed each complete released HDF5 matrix without any cell-type assignment. The 24Q library has 18,372 barcodes and 178.84 million UMIs. The 97Q library has 22,093 barcodes and 156.65 million UMIs. Unequal depth, recovery and composition are important.

| Transcript | 24Q UMIs | 97Q UMIs | 24Q per million | 97Q per million |
|---|---:|---:|---:|---:|
| Uts2 | 210 | 89 | 1.174 | 0.568 |
| Uts2b | 70 | 73 | 0.391 | 0.466 |
| Uts2r | 5 | 2 | 0.028 | 0.013 |
| Chat | 818 | 814 | 4.574 | 5.196 |
| Slc5a7 | 1,741 | 1,597 | 9.735 | 10.195 |

The 97Q/24Q Uts2 ratio is **0.48×** per million, opposite to 7–9 week whole-cord RNA. Ten entries account for 101 of the 210 units in 24Q and 36 of 89 in 97Q. The single largest entries are 40 and 7. Even subtracting 40 from the 24Q numerator for a leverage illustration leaves 170/178.84 greater than 89/156.65. This calculation cannot correct for a pool effect or establish cellular origin. Ambient RNA and multiplets are possible. There is no independent genotype replication. [Depth](results/pool_qc.csv) · [Full-library counts](results/pool_totals.csv)

The research question shifts toward whether the whole-tissue difference is present within the same subtype and tissue compartment. Compare existing matched tissue, nuclear and peptide data with independent animal labels if available. A result restricted to one measurement system changes how to use the marker. It would not alone identify a pathogenic mechanism.
