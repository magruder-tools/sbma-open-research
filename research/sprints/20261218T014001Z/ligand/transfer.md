# A four-gene signal outlasts the acute muscle response it might represent

**P60c and P60e · AI-assisted preliminary reanalysis · 18 December 2026 UTC**  
[Culture study and common controls](README.md) · [Inputs, methods and rerun](transfer-methods.md)

**A muscle biopsy with high Eda2r, Map3k14, Nfkb2 and Relb RNA would leave two questions open.** Is the pathway active now? If it is, which receptor is driving it? In older SBMA mice a four-gene average stays high, including after treatment to lower the androgen receptor. The wider response to EDA-A2 in cultured mouse muscle cells is missing or points the other way. In culture, another ligand can reproduce much of that acute response.

## P60c · What changes in older SBMA muscle?

**Prediction 17:19 UTC, results 17:31–38.** Before running these comparisons, we expected overlap with related inflammatory exposures and some divergence in structural genes after denervation or injury. We specified two sets of 100 genes each and asked whether those changes accompanied the four RNAs after treatment. The source was [GSE245799](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245799), primary mouse myotubes after 24 hours of EDA-A2 exposure, two libraries per condition. We used only the source comparisons to rank the genes. Previous analyses here had already studied the recipient cohorts.

We compared the average change in genes that rose most consistently after exposure with the average change in those that fell. A positive difference means more resemblance to this part of the acute response. We also compared each set with genes of similar abundance in both studies. No gene from the four-RNA average contributes to the broader score. Values below are within-study differences in log₂ units. **The magnitudes of the two columns have different meanings.** A larger number on the first scale need not imply a larger response on the second.

| Mouse muscle comparison | Four-RNA average | Matched difference, raised minus lowered genes |
|---|---:|---:|
| [AR113Q](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) vs WT, week 26 | +0.79 | −0.17 |
| AR113Q vs WT, week 52 | +1.02 | −0.21 |
| AR113Q after AR-lowering antisense vs WT, week 52 | +1.26 | −0.19 |
| Antisense vs mutant vehicle, week 52 | +0.24 | +0.02 |
| [AR100Q](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480) vs control, month 1 | +0.81 | +0.22 |
| AR100Q vs control, month 2 | +1.15 | +0.02 |
| [BAC SBMA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296707) vs muscle rescue, diaphragm weeks 15 / 26 | +0.26 / +0.54 | +0.05 / −0.04 |

**Where does the negative sign come from?** In 52-week mutants the genes EDA-A2 increased in culture barely shifted (+0.012 relative to matched genes). Those it suppressed **rose by 0.226**. With antisense those values were +0.050 and +0.236. Dropping the abundance adjustment gives −0.171 and −0.165 for the differences. Restricting or broadening the sets to 30 or 300 per side and changing the training normalization leave the negative signs intact. Whole-ranking correlations are **+0.031 and +0.002** across 10,644 genes. This is a difference concentrated in the selected tails. There is no evidence here for general transcriptional reversal.

The average also hides different responses. At week 52, antisense vs mutant vehicle gave −0.10 for Eda2r, +0.19 for Map3k14, +0.47 for Nfkb2 and +0.40 for Relb. In untreated mutants vs WT, Relb changed by only −0.02. With four animals per group and many comparisons, the data support checking for divergent responses. They cannot establish treatment failure or a harmful effect.

## A timing clue outside SBMA

In [SRP196460](https://doi.org/10.1038/s41597-019-0185-4), four pairs of denervated and opposite-side gastrocnemius at each time point give an early positive response followed by divergence. Each day samples different mice.

| Days after surgery | 0 | 1 | 3 | 7 | 14 | 30 | 90 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Four-RNA average | +0.10 | +1.25 | +2.80 | +2.85 | +1.97 | +1.70 | +2.24 |
| Matched difference | +0.06 | +0.30 | +0.03 | −0.12 | −0.29 | −0.39 | −0.31 |

At day 21 in [GSE217928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217928) the difference was −0.47 in whole tibialis anterior and −0.46 in isolated extensor digitorum longus fibers. The latter makes an explanation based **entirely** on nonmuscle cells less convincing. Selection of the surviving fibers, remodeling within fibers and muscle type remain serious alternatives. Contralateral loading can also change the reference limb.

**Impact 6/10.** Moderate confidence in the contrast and low confidence in its mechanism. Select direct measures of pathway activity before using a small set of RNAs as a readout of EDA-A2 action in SBMA. Potential 8 if the divergence independently predicts when receptor perturbation affects force or repair in diseased muscle.

**The strongest objection** is that receptor action could be real, transient, restricted to a cell type, driven by another input or sustained after a downstream adaptation. The [Grafton et al. preprint](https://doi.org/10.64898/2026.09.29.755413), version 1 abstract, reports attenuation of wasting with Eda2r silencing in SBMA mice. That functional experiment carries more weight on causality than this comparison between acute exposure and chronic tissue. We verified the abstract through the [bioRxiv record](https://api.biorxiv.org/details/biorxiv/10.64898/2026.09.29.755413). We could not independently check the underlying figures in this audit. The present result challenges the readout.

## P60e · A different ligand reproduces the key signals

**Prediction 17:21 UTC, results 17:31.** [Lala-Tabbert et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13216593/), especially Fig 6, provided a positive control. They had linked TWEAK to myomixer and Cxcl10 through RelB during fusion. We expected Mymx induction and asked how far the resemblance to EDA-A2 extended. The close numerical match across five RNA changes was unexpected.

| Exposure | Eda2r | Map3k14 | Nfkb2 | Relb | Mymx | Cxcl10 | Matched difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| [EDA-A2 24 h](README.md) | +0.40 | +1.14 | +1.93 | +1.02 | +1.27 | +1.45 | Training set |
| [TWEAK 12 h](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268411) | −0.01 | +1.02 | +1.79 | +0.93 | +1.33 | +1.58 | +1.17 |
| [TNF 72 h](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309438) | +0.24 | −0.94 | +0.89 | +0.91 | −0.48 | −0.15 | +1.02 |

TWEAK reproduces the direction and approximate size of five changes with little change in Eda2r RNA. TNF gives a similar broad difference with a very different six-gene pattern. Assay scales, stimulation times, culture conditions and cell sources differ. A near match here does not establish equivalence, independence from EDA2R or which ligand acts in vivo.

**Impact 5/10.** High confidence in the extracted values, moderate in the warning about specificity and low in any attribution of SBMA to TWEAK. Experimentalists can add a TWEAK–Fn14 comparator when assessing EDA2R dependence. Potential 8 if selective perturbations in comparable diseased fibers separate force loss from repair. Measure receptor availability, NIK protein, precursor p100 processing to p52 and nuclear RelB alongside force and fusion. Include both early and sustained readouts. Shared downstream changes alone do not identify the initiating receptor.

[Alternative explanations, additional negative comparisons and code](transfer-methods.md)

**Follow-up, 17:53 UTC.** [P60g,h](tissue.md) show strong sensitivity to differentiation, a null in one independent day-14 study and mixed evidence for fiber composition. Read those checks before interpreting the timing result.
