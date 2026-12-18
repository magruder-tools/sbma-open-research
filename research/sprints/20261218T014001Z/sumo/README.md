# A 370-fold Gapdh contrast that disappears in a read check

**H10a–e · 18 December 2026, 21:24–21:44 UTC · AI-assisted and preliminary.** [Chua et al., JCI 2015](https://www.jci.org/articles/view/73214) · [Supplementary Table 3, pp. 15–22](https://www.jci.org/articles/view/73214/sd/pdf/render/1) · [GSE60691](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60691) · [Read archive](https://www.ebi.ac.uk/ena/browser/view/PRJNA259286)

**Reprocess this muscle RNA study before using the additional androgen-response genes as a mechanism of endurance.** We reproduced the table counts and the key fold changes. The sequencing design and assignment of abundant reads limit what those changes mean. Nothing here overturns the separate functional observations.

## H10a · Why check this comparison?

[The fly analysis](../fly/) prompted an independent look at a related mouse experiment. Chua et al., Figs. 6–9, report improvements including endurance, survival and type I fiber area with SUMO-site changes, alongside extensive RNA differences. In contrast [Mukherjee et al., Figs. 1, 3–6](https://pmc.ncbi.nlm.nih.gov/articles/PMC2755854/) found that increasing SUMOylation could limit aggregation in cells. We inspected these full texts. There is no contradiction if aggregation, transcription and useful performance respond differently.

At 21:24 we expected Eda2r to stay high despite functional benefit. In the deposited KRKR vs MUT file the FPKM means are 24.12 vs 16.23. Sln, Uchl1 and Chrna1 also rise (85.93 vs 51.61, 15.11 vs 6.95 and 30.18 vs 19.47). The read check finds only 13 vs 7 exact Eda2r matches, and the groups have different sequencing runs. These are suggestive directions in unrelated RNA and functional observations. Do not infer that the pathway is harmful, harmless or required. **3/10 today, potential 7** if a balanced experiment confirms elevated signaling in the same animals with improved endurance.

## H10b · The comparisons cross instrument runs

[Sample descriptions](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60691&targ=gsm&form=text&view=full) identify WT, MUT, ASO and KRKR in groups of three. The MUT description in GSM1485987–89 calls SUMOylation blocked, though KRKR also explicitly carries the relevant changes. ASO is described as treated WT. The paper's Figure 9 instead names WT, AR113Q and AR113Q-KRKR. The fold reconstruction below identifies which **columns** correspond to the figure. It does not prove genotype. Direct sequencing at the two sites across the six expanded libraries was left incomplete. No genotype correction is asserted.

The RNA methods describe pools of six, each sequenced on one lane. We predicted a split from read depths before inspecting instrument headers. We verified the first **60,000 first-mate headers of each library**. All 720,000 agree within their library.

| GEO titles | RNA accessions | Instrument run, flow cell, lane |
|---|---|---|
| WT and MUT | SRR1556527–32 | 190, C26K6ACXX, lane 1 |
| ASO and KRKR | SRR1556533–38 | 314, C3TN6ACXX, lane 3 |

In these data a free run effect is inseparable from the four group effects. A linear additive run offset cancels from (KRKR − ASO) − (MUT − WT). That quantity combines two distinct biological contrasts. ASO is an active perturbation, so this is no pure correction for batch. WT vs MUT is within run. Both KRKR vs WT and KRKR vs MUT cross runs. **6/10.** High confidence in the header split and the design limitation. Its contribution to any one fold change remains unknown.

## H10c · A zero that means too much RNA

The two processed files contain **11 and 1 HIDATA flags** in ASO–WT and KRKR–MUT respectively. Acta1, Atp2a1, Ckm, Tpm1 and Tnnt3 are zero throughout ASO–WT, including RawFrags, despite abundant matching reads. In 180,000 first mates per group, 2,928 WT and 3,609 ASO have full 101-base exact matches specific to Atp2a1 within the reference transcript collections. Read the status before using any zeros.

We tried matching public read prefixes to RawFrags columns by maximizing a one-to-one log score across all libraries. The first attempt including all rows assigned **0/12** to the expected group. Excluding the 200 most abundant genes yielded 10/12 or 12/12 depending on mapping quality. Excluding just HIDATA in either table yielded **12/12**, with exact zero-based suffix correspondence. Within-gene ranks give the same 12 assignments even with flagged rows included. Some libraries are ambiguous individually. This is a reuse error we encountered and corrected. We have no evidence the authors made it. **5/10**, high confidence in the flag problem.

## H10d · Reproducing the paper

The supplement has **328 distinct rows**, including 11 specific to AR113Q, 96 shared and 221 specific to AR113Q-KRKR. The two threshold tests yield the printed 107 and 317. Six shared entries go in opposite directions. We could link every symbol. Excluding Aldoa because of its flag leaves 327 for an across-file check.

* Subtract the two log₂ fold changes in Supplementary Table 3. The direct log₂(KRKR/MUT) from GEO agrees within 0.01 for 326/327 and 0.05 for all 327. Read the sign carefully. The GEO log change is second group divided by first.
* Directly dividing the FPKM group means in the two files adds approximately **0.508 log₂** (1.42×) to **both** mutant-to-WT ratios. Subtracting this single fitted offset leaves a worst absolute discrepancy below 0.009 across both columns. We expected better agreement for MUT and were wrong. The offset is an empirical reconstruction, consistent with separate normalization. It is not the causal effect of an instrument run.
* Direct KRKR/MUT and ASO/WT log contrasts have the same sign on 265/327 rows, Pearson r = .926, rank correlation .657. The rows were selected, the two comparisons share an instrument contrast and extreme genes have high leverage. Shared biology remains possible.

**5/10**, high confidence in reconstruction. Anyone pooling the tables should use a common quantification and preserve the two thresholds, direct comparator and status flags. The set called specific to KRKR need not be significantly different between the mutants.

## H10e · Challenge the largest contrast with reads

Table 3 p. 16 gives Gapdh log₂ changes of −1.74 and +6.79. The difference implies about **370×** as much in KRKR as MUT. The direct GEO estimates give 3,900.52 vs 10.54 FPKM. ASO/WT independently uses different animals on the same two runs and also gives a large ratio, 5,752.04 vs 24.74.

First we aligned 60,000 first mates per library to Ensembl 102 cDNA with minimap2. Gapdh had 245 vs 329 assignments in KRKR vs MUT. We then counted exact matches of the complete 101 bases of each read in either orientation and discarded sequences matching more than one gene identifier in the combined Ensembl 102 coding and noncoding transcript files.

| Gene | Processed KRKR/MUT | Exact reads in MUT → KRKR | WT → ASO |
|---|---:|---:|---:|
| Gapdh | 370× | 71 → 50 | 102 → 71 |
| Cox7c | 12.3× | 29 → 20 | 17 → 13 |
| Tpt1 | 27.0× | 90 → 73 | 71 → 69 |
| Pgk1 | 9.2× | 32 → 31 | 37 → 43 |
| Rps29 | 359× | 14 → 13 | 17 → 8 |

**This challenges large processed ratios. It cannot identify their cause.** The samples use equal prefix depth, not equal total transcript abundance. Ordered prefixes can have tile effects. Exact matches in annotated transcripts do not establish uniqueness in the whole genome. Processed pseudogenes, read allocation, coverage, multimapping, library conditions and normalization remain plausible. Some other ribosomal transcripts yield very few uniquely assigned reads. These examples were selected after seeing the discrepancies. No inference about every mitochondrial transcript follows.

**6/10 today, potential 8** if a balanced reanalysis changes the pathway conclusion. Strong confidence that these exact sequences fail to show the huge increases. Limited confidence in locus attribution. The decisive check is a common full-length quantification against a genome including pseudogene competitors, with locus-specific junctions, exon coverage and assignment diagnostics. Then test independent animals balanced across runs. Keep the phenotype measurements separate.

## Reproduce

Use Python 3, numpy, pandas, scipy, requests, pyahocorasick, PyMuPDF and minimap2 2.27. Keep downloads and local intermediate tables outside the repository. [Inputs and checksums](inputs.py) · [Header and assignment code](check.py) · [Exact alternatives](exact.py) · [Table extraction](supplement.py) · [Summary](summary.py). The prefix hashes are in [small.json](small.json). The longer optional [site read screen](site_reads.py) is an unfinished acquisition step, excluded from these results.

```sh
set -e
d=$(mktemp -d)
python -B inputs.py "$d"
python -B check.py "$d" "$d/results" minimap2
python -B supplement.py "$d" "$d/results"
python -B summary.py "$d" "$d/results"
python -B exact.py "$d" "$d/results"
```
