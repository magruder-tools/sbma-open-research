# M02 and M03 · What changes when the training mice change?

**Correction, 18 December 2026, 04:32 UTC.** [M09c](M09bc.md) shows that acute injury alone raises the same score in two studies. The numerical decline survives. Its interpretation as restored nerve input would require independent evidence.

**Revised interpretation · 18 December 2026, 03:08 UTC. Preliminary AI-assisted mouse data analysis.** [Original estimates](README.md) · [Forecasts](forecasts.md) · [Methods](METHODS.md)

**M02.** The decline in denervation-like RNA after an AR-lowering antisense oligonucleotide (ASO) is robust to changing the training mice. **The additional shift toward the androgen receptor (AR) deletion pattern is fragile.** Do not use the original A score increase to infer that removing normal AR function carries a distinct transcriptional cost in treated mutants. The target experiment in [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) still has just four treated and four vehicle-treated mutant mice. The stress tests below reuse those same eight animals.

## Re-selecting the genes

The original estimate compared 52-week AR113Q mouse tibialis anterior after ASO with vehicle controls. With the genes fixed, every omission of a single test mouse preserved the signs. Changing the training mice instead allows selection of different genes. Among 1,000 resampled pairs of 50-gene panels, the median number retained from the original list was 22 for AR deletion and 36 for denervation.

| Treated minus comparator | AR deletion A | Denervation N |
|---|---:|---:|
| Original panel | +0.116 | −0.355 |
| Median over 1,000 resampled training sets | +0.020 | −0.394 |
| Middle 95% of these estimates | −0.259 to +0.202 | −0.576 to −0.198 |
| Training resamples retaining original direction | **571 / 1,000** | **1,000 / 1,000** |
| Resampling both training and test animals | 545 / 1,000 | 999 / 1,000 |
| Omitting one observation per training stratum | 695 / 1,024 | 1,024 / 1,024 |
| Omitting just one AR-training mouse | 6 / 8 | 8 / 8 |

Of the 1,000 training resamples, **998** passed every preselected calibration direction, including hormone perturbation and surgical denervation. Of those 998, **427** still reversed the A estimate. There is little basis for choosing among these plausible panels on the external tests. A minus N stayed positive in 995 of 1,000 training resamples, largely because N consistently fell. The two scores differ in scale, so their difference cannot quantify a tradeoff.

[Resampled estimates](results/retraining.csv) · [External checks](results/recalibration.csv) · [Feature retention](results/reselection.csv)

## A second test uses AR binding and expression

**03:09 UTC.** [Ghaibour et al., Fig. 8 and Fig. S9C](https://doi.org/10.1002/jcsm.13251) linked receptor binding to expression changes following myofiber AR deletion. We used the **154 genes** in [Table S2, second worksheet](https://pmc-oa-opendata.s3.amazonaws.com/PMC10401547.1/JCSM-14-1707-s001.xlsx) as an alternative, choosing 118 eligible symbols, of which 117 decreased in the original knockout counts. Their average expression relative to matched genes should decline as AR signaling falls. We subtracted target expression from background expression so that a positive score again means greater resemblance to deletion.

| Contrast | Mean score change |
|---|---:|
| Female myofiber AR knockout versus control on DHT | +0.494 |
| Male WT androgen withdrawal | +0.236 |
| Female WT androgen addition | −0.399 |
| 52-week AR113Q versus WT | +0.217 |
| 52-week ASO versus mutant vehicle | **−0.002** |
| Surgical denervation, whole tibialis anterior | +0.311 |
| Surgical denervation, isolated extensor digitorum longus fibers | +0.233 |

This alternative passed the three hormone checks and showed essentially no ASO change. The approximate 95% Welch interval was −0.087 to +0.084. The score also rose in SCA1 (+0.219) and R6/2 (+0.281) mouse muscle. An alternative limited to genes with binding near the transcription start site gave +0.040 with ASO, but failed gene coverage in the female knockout series. These results weaken a mechanistic reading of A. They cannot exclude a real loss of AR function offset by other changes.

Small source discrepancy found during selection, 03:06 UTC. Counting nonzero entries in the third worksheet reproduces the fourth worksheet, with 84 and 651 genes within 2 and 200 kb of a transcription start site. Results text around Fig. 8C gives 88 and 657 of the same 1,092. The 154-gene worksheet contains 153 of those 1,092 symbols. We follow the actual sheets in each case. [Window counts](results/cistrome_windows.csv) · [Target coverage](results/cistrome_panels.csv) · [All 152 comparisons including eight coverage failures](results/cistrome_effects.csv)

## M03 reference genes and M02 cell composition

**03:09 UTC.** In [Kuo et al., Fig. 1 and Supplemental Tables 1–3](https://insight.jci.org/articles/view/203215), three mutant and three WT mouse tibialis anterior samples contributed 27,216 nuclei to the reported 17 clusters. Their pooled marker tables show B2m enrichment in immune cells (34.1% positive), endothelium (32.1%), fibro-adipogenic progenitors (17.5%) and Ckm-hi myonuclei (16.1%). Between 50.1% and 50.5% of all B2m-positive nuclei fall **outside** those four clusters. Gapdh is a listed marker of two myonuclear clusters and endothelium. The tissue components contributing to the reference signal could change with disease. These are pooled detection frequencies. They cannot determine protein levels or fractions of whole-muscle RNA. Slc6a8 was absent from the marker lists, leaving its localization unresolved.

None of the 25 genes on the down side of N appear as markers outside the nine myonuclear clusters, while several on the up side appear as markers of immune, endothelial and progenitor clusters. Cell composition remains an alternative explanation even though isolated fiber preparations can also reproduce a denervation-like pattern. [Marker overlaps](results/cluster_panels.csv) · [Detection checks](results/cluster_counts.csv) · [Rounded bounds](results/cluster_summary.csv)

**Judgment.** Retain impact 5/10 for designing muscle RNA comparisons and discount the AR-specific treatment interpretation. High confidence in the training-set instability, moderate confidence in a partial decline in N in this experiment, low confidence about its mechanism. A wild-type drug arm, matched muscle composition, and independent innervation and receptor-activity measurements would distinguish several compatible mechanisms. Potential 7/10 if a robust reduction in the denervation-like score predicts improvement in matched muscle physiology.

## Reproduction

With Python 3.12, [requirements](requirements.txt) and assertions enabled, run `python replay_retrain.py ../cache`. The script verifies [original](data.csv) and [additional inputs](repeat_inputs.csv) and compares nine generated tables. The secondary analyses follow known original estimates. Their predictions are prospective only for these checks.

* [Resampling](retrain.py) holds the original 10,688-gene eligibility filter fixed. Draw with replacement four knockout mice, four controls and four denervation pairs within each of three days, seed 20261218. Repeat every sign, cross-study, omission and ranking filter from [M02](METHODS.md). Verify the exact original 200 genes and ranks before reporting results. A second independent draw within each ASO test group uses seed 20261219. Also evaluate all 4⁵ ways of omitting one observation from each of five training strata. Report 10, 25 and 50 genes per sign. The percentages and middle ranges describe algorithmic sensitivity, without population confidence or extra biological replicates. At 10 per sign, some draws had insufficient coverage for the female knockout test. The counts are in the linked tables.
* [Target comparison](cistrome.py) subtracts each eligible target’s log2(CPM + 0.5) from the mean across its five closest eligible background genes by log2 mean WT expression in the knockout training study. Controls exclude all targets and all 1,092 down-list genes. They can repeat between targets. Average across targets with all five controls mapped, requiring ≥80% coverage. The female knockout worksheet supplies normalized abundance instead of counts. Repeat allowing down-list nontargets and with median-ratio scaling for count matrices. Proximity to binding cannot establish regulation. Both analyses reuse GSE216372 in selection.
* [Published tables](clusters.py) use only the authors’ summary rows. Multiply baseline frequencies by 27,216, checking near-integer counts and the sum. For each reported three-decimal proportion allow ±0.0005 including ties, require a common total of positive nuclei compatible with every cluster and bound positives outside the listed clusters. There is no new reclassification, doublet calling or filtering. The prior project [quality-control audit](https://github.com/magruder-tools/sbma-open-research/blob/main/research/biomarker-cross-checks/README.md) found a discrepancy between the reported and reconstructable nucleus totals. Bounds here are conditional on the authors’ reported summaries. Each nucleus is one of many from a mouse.
