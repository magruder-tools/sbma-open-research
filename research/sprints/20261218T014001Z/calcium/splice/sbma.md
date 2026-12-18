# Is the developmental Atp2a1 splice junction detectable in SBMA mice?

**P65d · 18 December 2026, forecast 20:20 UTC, result 20:43, prior null recovered 20:48 · Preliminary and AI-assisted**  
[Age and injury controls](README.md) · [Gene-level analysis of the same mice](../../muscle/) · [Study design and labels](../../muscle/METHODS.md)

**The first look supports a small RNA difference. The estimated adult fraction remains above 99% in every library.** The sensible question is whether a rare splice choice marks a change in muscle state. There is no evidence here for enough of the corresponding protein to explain weakness.

## An earlier negative we initially missed

[Yu et al., 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2737058/) explicitly tested *Serca1* (*Atp2a1*) exon 22. The Results paragraph on *Mbnl1* following Fig. 1 reports no change in inclusion, citing **supplementary Fig. S2**. We saw their *Clcn1* and *Mbnl1* results before testing *Atp2a1*, then noticed this exact earlier test while checking the literature afterward. Their Methods generally specify males aged 3–5 months. We verified the main text and PDF. The publisher supplement and legacy PMC link did not yield S2 here. We cannot verify the assay's resolution, exact animals or estimate from that panel. A shift from about 99.92% to 99.53% inclusion can look small by one measure and several-fold by its complement. There is no basis yet for declaring the previous finding wrong.

## Equal read prefixes from older mice

[Kuo et al.](https://insight.jci.org/articles/view/203215), [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), [PRJNA1305455](https://www.ebi.ac.uk/ena/browser/view/PRJNA1305455). This is the **52-week** male tibialis anterior comparison, GSM9170951–GSM9170962, SRR34978266–SRR34978277. Four wild type (WT) vehicle, four AR113Q vehicle and four AR113Q receiving an androgen receptor-lowering antisense oligonucleotide (ASO). We verified titles against genotype, treatment, BioSample and run metadata. These are the same samples used for earlier gene-level contrasts and one technical prefix per library.

We predicted higher exon 22 skipping with disease and lower skipping with ASO. Count a read pair once per exact junction with 16 bases on each side in either mate and orientation. A pair can see both inclusion junctions. No conflicts with skip were detected. Use 100 × skip / (skip + mean of the two inclusion counts) **in each mouse**, then give all mice equal weight. This estimates a relative junction signal subject to fragment and mapping bias. It cannot by itself identify the fraction of complete molecules.

| First million pairs in each library | Skip pairs, summed | 22–23 | 21–22 | Mean skip % | Range % |
|---|---:|---:|---:|---:|---:|
| WT | 3 | 3,740 | 4,054 | .0758 | 0–.104 |
| AR113Q | 12 | 2,324 | 2,661 | .4710 | .185–.805 |
| AR113Q with ASO | 6 | 3,876 | 4,215 | .1475 | 0–.386 |

* The genotype difference is +.395 percentage points. Dropping any one mouse per arm gives +.259 to +.500. All 16 possible between-group orders agree. For ASO versus vehicle in mutants, −.324 points, −.498 to −.163 after dropping one per arm, with 15 of 16 orders in that direction. These orders reuse the same four mice per group.
* Absolute mean differences as large occur in **2/70 and 4/70** possible allocations, assuming exchangeable labels within each comparison. These are descriptive, unadjusted permutation tails in an exploratory program. Actual allocation blocks are unavailable. Exact skip counts per equal prefix alone give **8/70 and 24/70**. Loss and recovery of adult inclusion reads contribute strongly. The ASO–WT difference has a 36/70 tail. This cannot establish equivalence.
* The genotype and ASO directions withstand either inclusion junction alone, either junction counted as a union, exact flanks of 12, 20 or 24 bases, requiring every matched base to have Phred quality ≥20 and collapsing identical paired sequences. Such collapse can discard genuine repeats. The same instrument, flow cell and lane appear in all 12 prefixes. Whole-mate pass rates differ, particularly in read 2. Only **21** pairs supply all skip calls. The second half alone gives +.288 and −.137 points, with the latter spanning zero under single-mouse omission. These are ordered prefixes. A fresh slice is an important check.

## Sequence and denominator checks

We searched 119,414 release 102 Ensembl mouse cDNAs including both orientations. Each *Atp2a1* marker has just one transcript hit for every specified flank length. The inclusion markers hit ENSMUST00000032974.12, length 3,477. The skip marker hits **ENSMUST00000146973.1, length 681**. A short model can represent a real splice choice while lacking enough sequence to encode the pump. A separate literal search using the two cDNA ends reproduced all primary counts from the cached pairs. Eighteen skips have exact flanks of at least 32 bases each and 15 have at least 40. The full genome and every possible unannotated RNA were not searched.

Additional low-count checks are included for transparency. Only 3/11/5 pairs support the distal *Atp2a2* join in WT, mutant and treated mutant. The proximal word also matches processed pseudogene *Gm30970* on chromosome 14. **Do not interpret the proxy2b column as an isoform fraction.** The complete usual *Uchl1* bridge appears in 4/33/2 pairs and neither alternate path appears at this width. These low counts cannot rule out an alternate form. *Pln* and *Clcn1* checks are in the generated tables. The latter require competing acceptors and separate incoming and outgoing evidence.

**4/10 now.** Moderate confidence in the numerical contrast in these prefixes and low confidence in disease or treatment specificity. It can change a lab's choice of RNA control. Surgical [denervation strongly changes this junction](README.md), and the [denervated soleus literature](https://pubmed.ncbi.nlm.nih.gov/17010426/) describes higher RNA without detectable protein. A useful result across ages, independent models, patient tissue and matched repair controls could raise its impact to 6/10 for a state marker. Test the relative and absolute signals alongside fiber-type distribution. The exact prior null is a reason to keep the comparison quantitative and muscle-specific.

## Replay

Run in this directory with Python 3.12, requests, pandas, NumPy and pyahocorasick 2.2.0. [Source metadata and parsing](prefix.py) · [Prefix checksums](prefixes.json) · [Counting and perturbations](score.py) · [cDNA search and independent tally](verify.py). Fetches the first 80 MiB of each compressed mate to parse the first million pairs, validates paired headers and compares SHA-256, separate from whole-file archive MD5. About 1.9 GiB of sequencing input for this step. Local caches contain sequences and should stay local.

```sh
set -e
python -B prefix.py cache local --fetch
python -B score.py cache local results
python -B verify.py cache local results --fetch
```

The broad screen retains at least one exact 20-base match to either path or strand. Each requested signature contains one, verified by construction. Only exact calls are retained for the main comparison. The four widths, two quality settings, full, half and duplicate-collapsed sets and all comparison results are regenerated. Reuse these caches only with this version of the screen. Group totals and the arithmetic mean of the library percentages differ slightly.

**21:43 UTC follow-up.** [A second model and two earlier ages](ages.md). Relative support is stronger than evidence for any absolute increase.
