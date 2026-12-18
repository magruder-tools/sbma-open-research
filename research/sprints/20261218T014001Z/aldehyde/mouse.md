# P57b, P57i–j and P59 · Four muscle markers tell different stories

**Preliminary, AI-assisted · 18 December 2026 UTC · Mouse RNA only.** [Why ALDH3A1](README.md) · [Spatial screen](spatial.md) · [Sets of genes and rerun](ubr4/transfer.md) · [Code and contrast definitions](ubr4/transfers.py)

**Keep Uchl1 and Sln separate in SBMA experiments.** After prolonged antisense treatment in one mouse study, the most extreme fall in expression was Uchl1. Sln remained the most elevated transcript relative to wild type. This contrast is worth checking against muscle function, remodeling and cellular source. No clinical treatment response or origin of a blood protein follows from this analysis.

## P57b · A diaphragm prediction fails

[Li et al.](https://pubmed.ncbi.nlm.nih.gov/41831802/) report stronger Aldh3a1 induction in some more resistant muscles of an ALS mouse model. This motivated the 15:14 UTC prediction of elevation in BAC SBMA diaphragm versus muscle rescue. The observed log differences at weeks 15 and 26 were only **+.06 and +.07**, while Ankrd1 reached +2.46 by week 26. At week 26 omitting one mouse changes the Aldh3a1 estimate from as low as −.10 to as high as +.27. Small samples and low counts limit the negative result. A muscle rescue comparator may retain systemic effects.

**Even denervation gives conflicting results.** In one time course, Aldh3a1 rose late. At the same 14-day interval in a different gastrocnemius dataset it was almost unchanged despite marked increases in all three comparators. Sex, baseline expression, surgical model, residual innervation and muscle mixture deserve checking before using it to time loss of nerve supply.

| Selected contrasts | Aldh3a1 | Sln | Uchl1 | Eda2r |
|---|---:|---:|---:|---:|
| BAC diaphragm vs rescue, 26 weeks | +.07 | +.48 | +1.99 | +1.27 |
| AR113Q tibialis anterior vs WT, 26 weeks | −.07 | +4.10 | +2.69 | +1.60 |
| AR113Q vs WT, 52 weeks | +.45 | +4.81 | +3.88 | +1.67 |
| AR113Q antisense vs vehicle, 52 weeks | −.36 | −.93 | −3.24 | −.10 |
| AR100Q vs WT, month 2 | −.08 | +4.41 | +3.51 | +2.73 |
| SCA1 vs WT | +.74 | +5.58 | +7.01 | +2.72 |
| R6/2 vs WT | +.45 | +5.36 | +1.78 | +2.87 |
| Denervation day 3, SRP196460 | +.19 | +.56 | +1.94 | +3.30 |
| Denervation day 14, SRP196460 | +2.91 | +6.63 | +4.74 | +3.49 |
| Denervation day 14, GSE136627 | −.00 | +3.97 | +2.89 | +2.97 |
| Denervation day 21, isolated EDL fibers | +2.55 | +6.35 | +4.21 | +3.41 |
| Injury day 4 | +1.29 | +6.25 | +4.63 | +1.88 |
| Injury day 14 | +1.24 | +4.74 | +1.78 | −.50 |
| Cancer cachexia vs control | −.69 | +1.17 | −.31 | +2.72 |
| Fasting vs control | −.03 | −.76 | +.20 | +2.92 |

Entries are differences between group means of log₂(per-million abundance + 0.5). Counts, coverage sums and rescaled FPKM differ across studies. Interpret within rows and platforms. A floor near zero can compress some measurements. GSE136627 Aldh3a1 rounds from −.00081. Arm, pairing and normalization details are in the [replay instructions](ubr4/transfer.md#replay-and-scope). The other contrasts, marker ranks and omission ranges are generated with the same command.

## P57i–j · A real signal with many possible causes

At 15:48 UTC we expected larger Sln than Aldh3a1 changes after denervation and in SBMA. That holds in several models. The BAC diaphragm effect is much smaller than in the limb examples. [Previous SBMA work](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902403/), Figs 3 and S5, already describes changes with muscle and age. [Sod1 deletion](https://pubmed.ncbi.nlm.nih.gov/30073804/) and [casting](https://pubmed.ncbi.nlm.nih.gov/31433681/) provide important alternatives.

The [vitamin E deficiency study](https://pubmed.ncbi.nlm.nih.gov/19204867/) identified both Sln and Uchl1. Only two GeneChip extracts per group and no complete public matrix located in that check. A pair of transcripts elevated across injury and polyglutamine diseases provides little evidence of any single nutrient deficit. The 15:49 prediction about Aldh3a1 specificity also needs independent disuse controls. GSE240814 lacks both Uchl1 and Aldh3a1 in the available filtered table. Their absence cannot be treated as zero.

## P59 · A marked treatment contrast selected after seeing the data

In [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), 52-week male tibialis anterior, four mice per group, we ranked differences across 55,258 unambiguously named genes, including low and zero counts. Sln and Uchl1 rank first and fourth above WT. Uchl1 ranks first **down** in treated versus vehicle mutants. The log difference from WT remains +.64 for treated Uchl1 but +3.88 for treated Sln, which still ranks first. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13461168/) already reports partial reversal of muscle abnormalities in the bulk RNA analysis and Supplemental Table 4. These rankings use a different statistic from its DESeq2 tests.

Uchl1 is in our prior [denervation panel](../muscle/results/features.csv), and Sln is prominent in [another transfer screen](../muscle/results/transfer_features.csv). Published [injury experiments](https://pubmed.ncbi.nlm.nih.gov/39000437/) and [muscle studies](https://pubmed.ncbi.nlm.nih.gov/31356902/) precede this comparison. Joint induction can arise in loss of nerve input, muscle repair, or from changed cell proportions. Uchl1 rises in the isolated fiber preparation too, which narrows possible explanations without establishing purity, protein release or exclusive tissue origin.

**P57b 4/10, P57i 4/10, P57j 3/10 and P59 5/10.** Moderate confidence in directions for these selected contrasts, low in pathway or clinical interpretation. A researcher can use the divergent responses now to avoid summarizing these markers with one score. Potential 7/10 for P59 if independent treated cohorts show a response tied to function, supported by localization and protein measurements. A paired blood study would also need preanalytical and nonmuscle controls.

### Sources inspected

* [M01–03 study map](../muscle/METHODS.md) gives GSE296707, GSE305395, GSE329198, GSE217928 and GSE240814 matrix columns and unit definitions. [M06](../muscle/M06-methods.md) covers GSE221480. Average the two BAC regions within each animal.
* [M09 study map](../muscle/M09bc-methods.md) identifies SRP196460, GSE136627, GSE261089 (stage sheets, shared controls), GSE272083 and their public inputs. These are reused studies. Timed samples are cross-sectional between ages or days. Matched limbs provide within-animal contrasts where their keys are known.
* [P57k.3](ubr4/transfer.md) lists the broader 48-contrast screen and sensitivity tests. Many observations entered prior analyses. The extreme ranks were selected post hoc. There is no calibration of individual prognosis.

[How much of the change could one mouse explain? Nuclear proportions and detection constraints, P59d/g/h](uchl1/)
