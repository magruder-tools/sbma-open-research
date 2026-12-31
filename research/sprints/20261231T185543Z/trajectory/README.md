# What the motor neuron time series can tell us

**31 December 2026** · [Question and initial prediction](plan.md) · [Sample key audit](labels.md) · [Next comparison](transfer-plan.md) · [Reproduction](methods.md)

**[Before reusing the Hwang et al. expression table](supplement.md)**, check the gene names against the archived counts. We find a one-to-one row mismatch affecting all 336 negative coefficients. A [fresh fit of the original count matrix](refit.md) reproduces both studies’ totals and the row mapping.

The [Devine et al. preprint](https://doi.org/10.1101/2025.09.17.674754) links human development and mouse disease stage in SBMA. Two public deposits contain a particularly interesting human signal and a potential statistical trap. We recovered the full preprint after the first archive analysis. The [paper-to-file audit](preprint.md) clarifies the intended human direction. We have not verified the supplementary workbook or the authors’ working design. Our conclusions concern how to reuse the public files.

## Two decisions before further analysis

1. **Confirm the sample key.** At three stages, every human sample switches groups depending on the metadata field selected. Mouse genotype and age are exactly confounded in the factor field. The [cross-check against 84 archive records](labels.md) explains why a second download does not cure this. A corrected, de-identified sample key with reference levels is more valuable than more computation on the reads right now.
2. **Use a separate test for an age-specific claim.** The mouse p-values track a shared eight-degree-of-freedom test across the files. A gene can have a very small p-value alongside a near-zero effect at a particular age. Human table statistics do follow their printed coefficients. Neither release is a complete matrix of all genes across samples.

## One test can appear beside different age-specific estimates

The [mouse deposit](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15768) labels three files AR100 versus AR20. For all **9,736 shared stable gene IDs** at 3 and 12 months, the base mean, test statistic and raw p-value match exactly at deposited precision. None of the log₂ changes match exactly. **4,100 change sign.** The same pattern of shared statistics holds across all three ages for the 1,806 stable IDs present at 18 months. Adjusted p-values can differ.

| Mouse file | Rows | Stable gene IDs | Effect less than one SE in magnitude¹ | Effect more than 1.96 SE in magnitude¹ |
|---|---:|---:|---:|---:|
| 3 months | 9,818 | 9,737 | 5,163 | 1,766 |
| 12 months | 9,817 | 9,736 | 5,312 | 937 |
| 18 months | 1,817 | 1,806 | 588 | 477 |

¹ Counts in these last two columns use stable IDs only. For all 9,817 rows at 12 months, the corresponding counts are 5,367 and 940. These are scale checks, without multiple-testing control. They cannot replace the fitted contrast and its uncertainty.

All **21,452** mouse table entries reproduce the reported raw p-value within 0.51% relative error using a chi-square survival function on the statistic with eight degrees of freedom. Adjacent choices of seven or nine degrees reproduce zero at that tolerance. A comparison of nine group means against one mean would have eight degrees of freedom. Other designs could also give eight. [DESeq2 documents](https://github.com/thelovelab/DESeq2/blob/4a39c0169c773fc13ea8796236e6238807983629/R/results.R#L77-L85) how a likelihood-ratio test can appear beside a single coefficient. The exact models and exclusions require confirmation.

The 18-month file contains exactly the 1,817 row labels with the smallest raw p-values in the 12-month file, including 11 placeholders. Its maximum p-value is 5.60 × 10⁻⁷. Exactly 8,000 other 12-month rows fall outside that range. Absence from the last file does not establish resolution with age. [File counts](results/file_counts.csv) · [Distribution audit](results/distributions.csv) · [Shared tests](results/shared_tests.csv)

## Which hypotheses survive?

The [previously selected pair](../glia/replication-plan.md) was KCNIP4 and NRXN3. The human files leave their prediction **unresolved**. Neither appears by name or Entrez ID. We also did not recover MID1 or FAM135B. The mouse coefficients do not support a uniform increase in this pair across stages. The peptide genes warrant a closer look, including the results' dependence on developmental state.

| Mouse gene | 3 months | 12 months | 12-month estimate / SE |
|---|---:|---:|---:|
| Kcnip4 | 1.20× | 0.79× | −1.47 |
| Nrxn3 | 0.69× | 0.74× | −1.87 |
| Uts2 | 1.26× | 2.20× | 2.00 |
| Uts2b | 1.17× | 1.61× | 1.89 |
| Calca | 1.49× | 2.54× | 3.43 |
| Calcb | 1.60× | 1.64× | 2.10 |
| Ucn | 1.18× | 1.84× | 1.51 |
| Chmp7 | 0.98× | 1.003× | 0.035 |

Ratios are 2 to the power of the printed coefficient, read in filename order. No listed row for any of these targets at 18 months. Chmp7 illustrates the problem. Its 12-month adjusted p-value is 0.033 next to an estimated change of about 0.27%. A shared omnibus p-value does not demonstrate an age-specific effect. [All targets including omissions](results/target_lookups.csv)

These laser-captured spinal motor neuron coefficients are useful context for an [earlier high Uts2 signal in AR97Q whole cord](../../20261229T205741Z/neurons/mouse.md). They come from a different model, age and dissection. The two estimates alone cannot tell whether the peptide increase causes damage or compensates for it.

## A persistent signal in the human tables

The [human deposit](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15765) has 137, 151, 22, 395 and 3,399 rows at iPSC, day 7, day 14, day 21 and d28T. Every printed statistic matches the coefficient divided by its standard error within 4 × 10⁻⁸. Two day-14 and 35 day-21 rows have adjusted p-values at or above 0.05. The supplied lists cannot all be reconstructed with one simple adjusted p < 0.05 rule.

**All 209 stable IDs shared between day 21 and d28T agree in sign.** The Spearman correlation of these selected log₂ coefficients is 0.952. CALCB is one example, with printed coefficients −4.67 and −3.83. The preprint’s counts and examples support lower expression in SBMA at treated day 28. The raw sample assignments remain unresolved. The same donors may be represented across stages, selection concentrates large effects, and the exact base means agree across overlapping rows. This is a useful pattern to test elsewhere, with no claim of 209 independent replications.

When transferred to two older human cohorts, this pattern [reversed in one study and was unstable in the other](transfer.md). The disagreement matters for marker selection. A culture-state difference could masquerade as a universal disease signal.

An additional one-background comparison [supports the direction for PRKG1](related.md). The observed discrepancy between a published supplement and archived counts prompted [two further checks](reconciliation-plan.md).

[Independent processing of two series](counts.md) confirms the large single-gene discrepancies and weakens the ARHGEF4 prediction.

[BCOR and the possibility of a line-specific effect](bcor.md) · [Test of a developmental motor neuron program](pool-plan.md)

[Two spinal levels give opposite Fam135b directions in mouse development](pool.md)

[Transfer to 42 whole spinal cord samples in SBMA mouse studies](cord.md) · [Follow-up on two Mid1 changes](mid-rest-plan.md)

[A sex-marker outlier and a figure label to verify](t01-plan.md) · [All sample markers](results/cord_linked.csv) · [Cross-checks](cord_audit.py)

[Which contrast the two reported PCR p-values support, plus two source-table checks](fig10.md) · [Plan to check the direction in a separate expression series](axis-plan.md)

[Targeted read check and influence of one testosterone-group sample](t01.md) · [Reproducing the analysis](read-methods.md)

[Testing expression changes in a separate group of animals](axis.md) · [A possible regional confound for Mid1](par-plan.md) · [External maturation comparison](patel-plan.md)

[All 42 libraries and the unusual direction of Mid1 matches](strand-plan.md) · [Counts by marker](results/read_union_markers.csv)

[Do the two deposits share a pattern at the individual sample level?](overlap-plan.md)

[Nine possible control pairs change interpretation of the two deposits](pairing.md) · [Expression comparisons](results/mouse_pair_arm_pairs.csv) · [Exact fragments in the untreated groups](results/overlap_full_summary.csv)

[An external check of REST-regulated genes](rest-specific-plan.md)

[Is part of Mid1 measuring a repeat?](locus-plan.md) · [Strand counts](results/strand_by_region.csv) · [Ranking and multiplicity](results/mid_reassign.csv) · [Why check the anatomical level?](position-plan.md)

[Selected external spinal levels and predictions](segment-plan.md) · [Independent Mid1 check](cnv-plan.md) · [Mid1 and Erdr1 ranks](results/par_rank.csv)

[Why a strong mouse Mid1 result loses priority](mid1.md) · [Which spinal-level prediction failed](position.md) · [Hox figure](results/hox.svg)
