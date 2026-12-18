# Reproducing P60c and P60e

AI-assisted public reanalysis · 18 December 2026 UTC · [Results and limits](transfer.md) · [P60b,d](methods.md)

From this directory use Python 3.12, NumPy, pandas 2.2.3, SciPy, openpyxl, xlrd, requests and h5py. Keep inputs outside version control.

```bash
python ../muscle/acquire.py cache training test meta control severity ext extmeta transfer
python adjacent.py inputs cache --fetch
python probe.py inputs cache results
```

[acquire.py](../muscle/acquire.py) selects 64 files by role from the earlier manifests. [adjacent.py](adjacent.py) checks the two culture experiments and five further series, including sample records and expression files. See [GEO source URLs](../muscle/data.csv), [timing and injury cohorts](../muscle/M09bc-methods.md), [arm definitions](../muscle/METHODS.md), [AR100Q checks](../muscle/M06-methods.md) and [P57k.3](../aldehyde/ubr4/transfer.md). Recheck the source if any live metadata digest changes. Replaying against the isolated 64-file cache and the same local GEO files reproduced seven CSV files byte for byte. No individual data or third-party matrices are included.

## The two questions

1. Does an average of four RNAs agree with the response of other genes to direct EDA-A2 exposure? We chose **Eda2r, Map3k14, Nfkb2, Relb** as receptor and signaling candidates. This average differs from the earlier M09c denervation measure. The genes were chosen with knowledge of the literature and previous studies of these cohorts.
2. Can another stimulus reproduce the response? TWEAK was a deliberate positive comparator. We checked TNF, OSM, IL-6, LIF, injury, fasting and other interventions. Screens share controls, studies and genes. The 61 comparisons do not represent 61 independent replications.

## Ranking and scoring

[probe.py](probe.py) uses [challenge.py](challenge.py) and [joint.py](joint.py). Start with mean abundance ≥5 counts per million (CPM) in the four [GSE245799](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245799) libraries. Use only unique symbols that agree across the M023 and [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) stable-ID annotations. This annotation check is independent of the recipient expression values. Exclude 72 prespecified and exploratory watch-list names, including the four above, genes examined in other parts of the project and additional cytokine markers. This leaves 10,644 genes.

Take log₂(CPM + 0.5). For the upper set use the largest values of **minimum treated minus maximum control**. For the lower set use the smallest values of **maximum treated minus minimum control**. Each inequality then holds in all four cross-arm comparisons. For 100 per side the separation cutoffs were +0.483 and −0.298. Repeat at 30 and 300 and with median-ratio size factors and log₂(normalized counts + 1) at 100. Only training changes for the latter. The gene sets depend on just two source libraries per arm.

Within each available study, compute the average log expression of the upper set minus that of the lower set, then compare arms. Also subtract the mean for middle genes in the same abundance stratum before computing each set average. [Matching code](../aldehyde/ubr4/neighborhood.py) uses the joint 8 × 8 quantiles of source mean CPM and pooled recipient mean log abundance, with deterministic ordinal ranks for ties. Discard strata lacking middle genes in the matched estimates. Subtracting matched means can change the sign. Bins are rebuilt per comparison so matched effects do not add across arms. The fasting by injury interaction uses pooled differences in place of abundance on the recipient side. Emphasize its unadjusted contrast. Whole-ranking correlations use mean source change and recipient group change.

**Correction to the pilot.** Initially both estimates excluded genes without occupied matching strata. The final unadjusted comparison retains all available ranked genes. The absolute change across 244 comparisons was at most 0.058 and matched estimates were unchanged. We also removed the duplicate route to [GSE313229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313229) in the original two-screen pilot. Use one paired route for those samples.

## New comparators and checks

* [GSE268411](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268411), supplementary 12h T vs UT FPKM table. Use trial numbers 1–3 in both arms and verify treatment in titles and sample fields. Spearman correlation of our log₂(FPKM + 0.5) changes with author log fold change is 0.99954 for 8,163 genes with mean FPKM >5 and available changes. Trial pairing is a design assumption. [Primary study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13216593/), Figs 1–6.
* [GSE309438](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE309438), raw count table, three controls and three TNF exposures, 72 h by sample fields. We used the deposited data and descriptions. Count-based log₂(CPM + 0.5). Map Gm7325 to [Mymx](https://www.uniprot.org/uniprotkb/Q2Q5T5/entry) and Tmem8c to Mymk where newer names are absent.
* [GSE252533](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252533), C2C12 FPKM table. Follow AR97Q and AR24Q columns and source fields. Four libraries per group. The four-RNA average increased +0.45 and matched difference was −0.02 despite Mymx +2.08 and Mymk +2.46. This is a previously examined series with inconsistent metadata. A culture result cannot establish what happens inside adult muscle.
* [GSE100686](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE100686), soleus FPKM workbook and sample fields. Four shEda and four scramble libraries in an obesity model. Four-RNA change −0.032 and broad +0.108 provide little support for a general inverse response to reducing Eda. This design differs from direct exposure of muscle and lacks an isoform-specific readout.
* [GSE313229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313229), 16 HTSeq files. Check mouse number, replicate, right injured side and left saline side in the file keys, titles and protocols. Within each diet four paired mice provide the 5-day injury contrast. Four-RNA differences +1.61 and +1.63 with ad libitum feeding and intermittent fasting compare with −0.06 and +0.02 for the matched response. The between-diet difference of within-mouse injury effects is only +0.027 for the four genes. Mymx differs by +0.55 on the saline side and +0.78 on the injury side, interaction +0.24 before rounding. [Fasting study abstract](https://pubmed.ncbi.nlm.nih.gov/42982041/) motivated this comparison. RNA at one time point cannot resolve fusion efficiency.
* [GSE222208](README.md), comparisons with shared controls and direct comparisons between treated arms overlap the source. These provide no independent validation. The remaining 46 contrasts use [transfers.py](../aldehyde/ubr4/transfers.py), including the same studies used to test other marker sets. In GSE296707 the two diaphragm regions contribute one average of log expression per mouse. Omit the disputed WT arm of GSE193539 and avoid drawing conclusions from that series.

## Uncertainty and files

The two-sided permutation fractions are descriptive. Use paired sign flips for trial or limb pairs and all fixed-size allocations for independent groups. Suppress permutation for unclear limb links in GSE136627 and the GSE193539 treated comparison. Sample linkage in GSE217928 and some other cohorts is uncertain. At n = 4 per unpaired arm there are 70 allocations and the smallest symmetric two-sided fraction is 2/70. At four pairs it is 2/16. These screens lack a confirmatory error budget. They test neither treatment equivalence nor causal mediation. Read the omit-one extrema with the same limitations.

The four `*_tails.csv` files report selected names, source abundance (column `spatial`, inherited from earlier code), mean change, extremes and side. `all_markers.csv` contains 4,299 available marker comparisons, `all_four.csv` contains 61 four-RNA contrasts and `all_response.csv` contains 976 estimates with counts of genes contributing. Preserve the method field. FPKM, transcript abundance, recount3 coverage and library count scales differ.
