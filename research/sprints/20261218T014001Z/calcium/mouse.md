# After denervation, sarcolipin RNA can move in either direction

**P61a–b · 18 December 2026, 17:49–18:52 UTC · AI-assisted, preliminary**  
[Earlier comparisons](../aldehyde/mouse.md) · [Human comparison](reference.md) · [Reanalysis](muscles.py) · [Separate R input check](muscles.R)

**Why SBMA researchers might care.** A large increase in mouse tibialis anterior sarcolipin (Sln) accompanies several forms of muscle disease. Normalizing to the RNA for the two major muscle calcium pumps does not remove it. The direction of the response to nerve injury depends on muscle and time. A marker followed in one limb muscle could be misleading in another or in a cranial preparation. Even the healthy human and mouse fiber comparisons can point in opposite directions.

## P61a · A facial muscle counterexample

In the [mouse whisker study, Figs. 3–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC6485730/), a direct light-evoked movement response increased after denervation. The paper compared its RNA profile with soleus. We looked again at the genes accompanying a [rising denervation signal](../ligand/tissue.md). In [GSE121590](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121590), **Sln rose at day 1 but fell on all three lesioned sides at day 3 and all three at day 7**. Day 7 intact TPM was 42–59 versus 4–10 on the lesioned side. In the four corresponding gastrocnemius comparisons from [SRP196460](https://doi.org/10.1038/s41597-019-0185-4), the mean Sln change was strongly positive. Different mice contributed on different days.

Here and below we report mean differences of log₂(value + .5). For a pump-referenced measure subtract log₂(Atp2a1 + Atp2a2 + .5) **within each sample** before comparison. This is a descriptive index of RNA allocation. Counting reads does not measure the number of pump or inhibitor proteins.

| Preparation, time since nerve injury | Sln | Relative to both pumps | Chrng | Scn5a | Eda2r |
|---|---:|---:|---:|---:|---:|
| Whisker pad, day 1 | +.94 | +1.14 | −.08 | +3.19 | +.87 |
| Whisker pad, day 3 | −1.53 | −1.55 | +5.71 | +4.74 | +1.92 |
| Whisker pad, day 7 | −2.86 | −2.19 | +5.16 | +3.55 | +2.52 |
| Soleus, day 3 | −1.39 | −.17 | +6.03 | +6.18 | +3.25 |
| Gastrocnemius, day 3 | +.56 | +.91 | +4.10 | +5.99 | +3.30 |
| Gastrocnemius, day 7 | +3.48 | +4.02 | +4.65 | +5.35 | +3.68 |
| Tibialis anterior, 48 hours | +.82 | +1.05 | +2.40 | +7.28 | +4.75 |

**Attempts to falsify the facial-muscle interpretation.** Removing the half-unit offset, or using .05 or 1, preserves the negative pump-relative changes on both later days. At day 1 only two of three individual pairs increase after pump referencing. The soleus also loses Sln after denervation, so a fall by itself does not explain the unusual movement response. In soleus, Atp2a1 also falls by 1.49 log₂ units. Just two of four between-group orders favor a higher pump-relative value. In contrast, whisker day 3 shows near-zero pump changes (+.026 and −.055). Whisker day 7 Myh7 rises +.20 while soleus day 3 Myh7 falls −2.72. A single slow-muscle marker does not capture these responses.

Starting Sln relative to pumps appears higher in soleus and whisker samples than in gastrocnemius or tibialis. However, muscle, age, tissue dissection including skin, basal cell composition, injury protocol, times and assay scale vary together. An apparent association of the starting level with subsequent change would also suffer mathematical coupling. There are too few comparable muscles here to identify a baseline-dependent rule. No linkage of an RNA measurement to an individual movement experiment or to human bulbar function is established.

## P61b · A prediction and an intervention check

After seeing the whisker versus gastrocnemius disagreement and the soleus direction, we predicted a rise relative to the pumps in additional fast-muscle comparisons despite shared increases in markers of denervation. [GSE111573](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111573) gave the predicted result in all three wild-type matched labels and all three H2A.Z double-knockout pairs. In WT, +1.05 on the above scale became +1.37 using the deposited length-adjusted expression. [GSE217928](https://pmc.ncbi.nlm.nih.gov/articles/PMC10904387/) day 21 changes were +8.38 in whole tibialis anterior and +7.23 in isolated extensor digitorum longus fibers. Preparation and muscle differ within that study. They are not two independent replications or a clean cell-purity experiment.

In [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), 52-week male AR113Q tibialis anterior versus WT, the pump-referenced difference is **+5.28**. Treatment versus vehicle in the mutants gives −1.53. Treated versus WT remains **+3.75**. All 16 cross-group comparisons within each contrast follow its mean direction, including with offsets 0, .05 and 1. Each group has only four mice. Uchl1 came much closer to WT in [P59](../aldehyde/mouse.md). The choice of pump is important. Relative to Atp2a2 alone, the treated versus vehicle difference nearly vanishes (−.05). Either an incomplete response or shifts in slow-pump expression could be relevant. This result gives no reason by itself to inhibit sarcolipin.

SCA1 and R6/2 mouse disease comparisons gave +6.71 and +6.26 on the same two-pump index. Even high values in SBMA are therefore hard to interpret as evidence for one disease mechanism. The comparison labeled amir in the replay is [disputed](../muscle/M05.md). Do not interpret it as treatment efficacy.

**Healthy composition check.** In [GSE244547](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244547), mouse untrained type I soleus versus IIb EDL gives Sln +11.04, Atp2a1 −3.14 and Atp2a2 +12.31 on the log₂(CPM + .5) scale. The large Sln result is partly floor-dependent. FPKM gives +10.71. Whole soleus versus EDL at 3 and 24 months gives Sln +4.77 and +4.82 ([GSE287451](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287451)). These observations compare different muscles. The human study used IIa and I in one muscle. The mouse IIb contrast cannot stand in for it.

**Assessment.** P61a 5/10, high confidence for the direction in these processed samples, low for explaining movement. P61b 5/10, moderate confidence in the conditional comparisons, low for a causal or clinical interpretation. Model researchers can specify time and muscle and measure the two pumps separately. A replicated same-animal series with fiber type, contraction, relaxation, SLN and both pump proteins would be a much stronger test. Potential 7/10 if these measurements explain divergence between clinical muscle groups or between treatment responses.

## Methods and audit

* [Whisker data and alignment](../ligand/tissue-methods.md). Match day and side to each library and the paired numbers in the processed TPM table. Check GRCm38 release 102 transcript ENSMUST00000048485.6 for Sln. Compare within day only. Three pairs per day. [Gastrocnemius](../muscle/M09bc-methods.md) uses per-million coverage on the M09 mapped gene set, four pairs per day. Do not compare TPM directly to coverage.
* [Soleus GSE58669](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58669), six FPKM files in the raw TAR, two libraries per group. [Study](https://pubmed.ncbi.nlm.nih.gov/26483211/). Each file has 65,415 rows but 21,792 distinct rows. Exactly 21,787 distinct rows appear three times. Deduplicate identical rows and retain only unambiguous names. Use FPKM, not the unscaled fragment counts, for single-gene comparisons. Fragment columns are only a sensitivity for within-library ratios. The knockout comparison is against denervated WT, not intact WT.
* Tibialis anterior [RNA-Muscle workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE111nnn/GSE111573/suppl/GSE111573_RNA-Muscle.xlsx), sheet RNA-Muscle. Column A is the key. B:M raw counts, N:Y normalized, Z:AK adjusted by length, AL symbol. Sln row 12382, Atp2a1 row 7955, Atp2a2 row 7293. Confirm stable gene IDs with M023. Compare denervated with innervated sides within genotype and matching replicate numbers. Check day and pairing in GEO sample descriptions. Double knockouts here and in GSE58669 affect different genes.
* Reuse [48 earlier contrasts](../aldehyde/ubr4/transfer.md) with [arm definitions](../muscle/METHODS.md) and [fiber, whole-muscle and annotation checks](../ligand/tissue-methods.md). In GSE303861 the deposited count file lacks Sln and Atp2a1. Keep them missing. In cohorts with multiple libraries per animal, first average logged abundance within the animal. When reversing the log for a sensitivity, this reconstructs a shifted geometric mean. For groups with unverified pairing only count all between-group orders. They are dependent. We make no formal multiple-testing claim.
* The exploratory output covers 38 selected individual genes and four Sln measures where present. There are 73 contrast-by-scale rows with all three target genes, including multiple views of the same comparisons. The separate and joint runs gave the same 1,116 index rows and 2,750 gene rows. The independent R parser checks 24 index means and ordering counts across six contrasts and four offsets from the source tables.

Run with the [transfer environment](../ligand/transfer-methods.md) in the full sprint tree, R 4.5 with readxl and system tar.

```sh
python -B ../muscle/acquire.py cache training test meta control severity ext extmeta transfer
for k in new extra transfer
do
  python -B muscles.py inputs cache results "$k" --fetch
done
Rscript muscles.R inputs results
```
