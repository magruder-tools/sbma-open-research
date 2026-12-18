# Four cytokine responses share two control libraries

**P60b and P60d · 18 December 2026 UTC · AI-assisted preliminary reanalysis**  
[Do the RNA changes transfer to SBMA? P60c,e](transfer.md) · [Methods, exact checks and code](methods.md) · [Related SBMA muscle-nucleus analysis](../aldehyde/uchl1/cell-results.md)

For an SBMA researcher asking whether diseased muscle resembles cells exposed to EDA-A2, a useful comparator is another stimulus in the same cell system. Two public datasets make that comparison unusually direct. **Use ten distinct myotube libraries across these studies. There are twelve accession records.** The difference matters for estimates of how much two responses share.

## P60d · The same sequencing controls under different accessions

**Clue and prediction 17:20 UTC, verified 17:25.** We noticed the first gene had exactly 3,154 counts in two control files. We predicted common controls, then compared every count vector, the archive metadata, and 10,000 read pairs in each of 12 accessions. The two pairs below had identical count files after decompression, including 53,647 genes and five summary rows per library.

| [GSE222208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222208) · 48 h labels | [GSE245799](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245799) · 24 h labels | Read pairs listed for each | SHA-256 prefix of decoded counts |
|---|---|---:|---|
| [GSM6917973](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6917973) · SRR22985191 | [GSM7849239](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7849239) · SRR26441206 | 34,235,570 | 81fedd70883f054d |
| [GSM6917974](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6917974) · SRR22985190 | [GSM7849240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7849240) · SRR26441205 | 34,285,998 | db5dab7b6d80cfda |

For **both mates of both pairs**, all 10,000 sequences and all sequencing coordinates agreed in order. No other pair among the 66 library pairs shared any sampled coordinates. All samples showed the same sequencing lane in their prefixes. The raw archive representations differ in quality strings and record headers. Only prefixes of read files were examined. This establishes reuse of the control measurements for comparisons of these deposited data.

**The timing is consistent with a common harvest.** [Domaniku-Waraich et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11031427/), Fig 1F and methods for culture and RNA sequencing, specify 48 h exposures to oncostatin M (OSM), leukemia inhibitory factor (LIF) or interleukin-6 (IL-6), with harvest 72 h after differentiation began. [Agca et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11446705/), bulk RNA sequencing methods, specify 48 h differentiation followed by EDA-A2 for 24 h. Their Fig 6A images instead show 48 h of exposure. Both sets of GEO extraction records give the 72 h harvest point. This design can legitimately use a common control. I found no explicit map linking these two control pairs in the inspected methods and deposit descriptions. The relationship of the independent culture batches is unresolved.

### Why the overlap changes an inference

![Control-sharing sensitivity for four response pairs](shared.svg)

If we subtract the same imperfect estimate of baseline from two responses, both inherit the same error. Compare IL-6 and EDA-A2 across 10,751 genes averaging at least five counts per million (CPM). Using both control libraries gives **r = 0.300**. Using just the first control on both sides yields 0.492, or 0.447 with just the second. Now give each response a different control. The two possible assignments give **0.020 and −0.083**. This last comparison holds the number of controls per response at one. Under the same test OSM and LIF retain correlations of 0.629 and 0.636. Rank correlations and a second normalization method agree on this distinction.

**Limits.** Splitting controls increases noise relative to pooling. A real response can be small, heterogeneous or concentrated in a few genes. Neither split is a new biological experiment. The exercise shows how strongly the apparent overlap depends on the denominator in these data. It does not prove lack of shared biology. The two studies’ separate functional measurements have not been deduplicated by this RNA check.

**Impact 4/10 for SBMA.** High confidence in the control relationship and the numerical sensitivity. Count the controls once in a combined model or compare treated arms directly. Moderate confidence in the consequence for pathway comparisons and low in clinical relevance. This result concerns evidence accounting in related muscle studies. A replicated change to an SBMA target choice on a separate, duration-matched experiment could raise the impact to 6.

## P60b · What rises after direct EDA-A2 exposure?

**Forecast 17:12 UTC, results 17:19 and 17:24.** We predicted induction of Nfkb2 with a smaller Map3k14 response. Both increased in mouse primary myotubes. The comparison uses two libraries per condition. Values below are mean changes in log₂(CPM + 0.5) from the common untreated group. The last three columns are longer exposures.

| RNA | EDA-A2 at 24 h | IL-6 at 48 h | LIF at 48 h | OSM at 48 h |
|---|---:|---:|---:|---:|
| Eda2r | +0.40 | +0.03 | +0.07 | −0.02 |
| Map3k14 | +1.14 | −0.06 | −0.13 | −0.14 |
| Nfkb2 | +1.93 | −0.10 | +0.33 | +0.39 |
| Relb | +1.02 | −0.14 | +0.28 | +0.31 |
| Mymx | +1.27 | +0.23 | +0.19 | −0.06 |
| Cxcl10 | +1.45 | +0.01 | +0.62 | +1.49 |
| Fbxo32 | +0.70 | +0.12 | +0.44 | +1.17 |
| Trim63 | +0.88 | −0.22 | −0.06 | −0.15 |
| Sln | +0.38 | +0.80 | +0.96 | +1.10 |
| Uchl1 | +0.07 | −0.12 | −0.29 | −0.28 |

**Eliminate the common control.** Both EDA-A2 libraries exceeded every IL-6, LIF and OSM library for Eda2r, Map3k14, Nfkb2, Relb and Mymx. Smallest gaps were +0.22, +1.11, +1.49, +0.52 and +0.88 log₂ units, respectively. Exposure length and stage at first exposure differ, and the groups are very small. These genes cannot identify which ligand acted in a new muscle sample.

**Why study muscle fusion alongside wasting?** The strong Mymx response arose alongside Fbxo32 and Trim63, two genes linked to protein breakdown. Mymk, another fusion gene, changed by just +0.04. [Arabaci et al., abstract](https://pubmed.ncbi.nlm.nih.gov/42982041/) report a fasting-associated role for EDA2R–NIK in myomixer expression, fusion and regeneration. [Lala-Tabbert et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13216593/) independently connect TWEAK and alternative NF-κB signaling to Mymx and Cxcl10. Here the expression measurements pool cells. They cannot show that an individual cell is both atrophying and fusing, or establish what the balance would be in an adult with SBMA.

**Impact 5/10.** High confidence in the arithmetic and modest confidence in the biological generalization. A receptor-blockade experiment in SBMA should measure repair or fusion and force alongside atrophy. The [single-nucleus study](../aldehyde/uchl1/cell-results.md) and these acute culture data measure different features. Neither establishes persistent receptor activity after androgen receptor lowering. Potential 8 if independent diseased muscle shows that the timing or cell type of receptor action changes the balance between force, wasting and repair. No clinical intervention follows from these data.
