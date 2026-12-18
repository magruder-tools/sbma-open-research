# Do the receptor and downstream RNA signals share nuclei?

**P59e, f, i and j · 18 December 2026 UTC · AI-assisted and preliminary**  
[Source recovery](README.md) · [How to reproduce these checks](cell-methods.md) · [Kuo et al., Fig 1 and Supplemental Tables 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13461168/) · [GSE305396](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396)

Three untreated AR113Q and three wild-type (WT) male mice, 52 weeks old, tibialis anterior. The study’s antisense-treated bulk RNA samples came from a separate cohort. **These nuclei cannot establish what persists after treatment.**

## P59e · Joint RNA detection offers little extra evidence for EDA2R signaling

**Forecast 16:36, updated 17:06 and 17:14.** Disease-associated muscle nuclei should show increased Eda2r. We asked how often the transcripts for the receptor and three signaling proteins appear together after accounting for which mouse and which sort of nucleus was sampled. [Earlier ME-11–13](../../../../biomarker-cross-checks/README.md) describe the bulk and cluster-level evidence.

Among 26,786 nuclei passing our default filter, Eda2r detection averaged **17.85% in mutants and 8.23% in WT**, giving each animal equal weight. Requiring three indications of muscle identity and excluding nuclei resembling myotendinous junctions (MTJs) by either classifier left a difference of **+11.87 percentage points**. Across eight quality filters the difference was +7.50 to +15.02 points. Allowing mitochondrial fractions above 10% led to some overlap between arms.

| Paired with Eda2r | Mutant observed / expected, all nuclei, mouse only | Mutant observed and expected, comparable muscle nuclei | WT observed and expected, comparable muscle nuclei |
|---|---:|---:|---:|
| Map3k14 (NIK) | 1.40× | 316 vs 311.46 | 283 vs 248.77 |
| Nfkb2 (precursor p100) | 1.23× | 32 vs 29.59 | 24 vs 23.99 |
| Relb | 1.08× | 71 vs 71.18 | 109 vs 91.59 |
| Hprt, comparison | 1.41× | 270 vs 267.05 | 163 vs 143.62 |
| Polr2a, comparison | 1.42× | 788 vs 781.60 | 275 vs 290.17 |
| Runx1, exploratory | 1.72× | 564 vs 500.33 | 189 vs 163.37 |

The expectation preserves each gene’s detection rate within mouse, estimated muscle state and bins of RNA depth, complexity and mitochondrial fraction. It removes both genes from the matching variables. Using binary rather than expression-based labels, or a graph built from other genes, gave mutant ratios of 1.00–1.01 for Map3k14, 1.08–1.10 for Nfkb2 and 0.96–0.97 for Relb. With no class assignment and just the structural gate and quality bins the ratios were 1.04, 1.11 and 0.99.

**Read this as a limit on one argument.** More opportunities to detect RNA explain a substantial part of the overlap. Conditioning on cell state could also remove a real biological effect. Only 32 mutant muscle nuclei were positive for both Eda2r and Nfkb2 by the primary rule. Sparse capture can obscure interactions. Muscle fibers share cytoplasm across nuclei. Ligand can act between cells. [Verhelst et al., abstract](https://pubmed.ncbi.nlm.nih.gov/26260321/) describe NIK accumulation, p100 processing to p52 and nuclear p52/RelB. Each would escape a same-nucleus RNA test. [Cancer cachexia](https://pubmed.ncbi.nlm.nih.gov/37165186/) and [regeneration](https://pubmed.ncbi.nlm.nih.gov/42982041/) supply different experimental contexts for the pathway. Neither establishes the role of the receptor in these older mice.

### Which transcript is a defensible denominator?

In the stringent muscle gate excluding MTJ, standardizing each gene to the same distribution of capture conditions across mice gives Eda2r detection of 6.42–9.62% in WT and 20.72–27.65% in mutants. Nfkb2 is 0.76–1.21% and 1.63–2.47% respectively. The four candidate references also change. For each column below we divided within each mouse before comparing group means. Values are **log₂ mutant / WT**, without pseudocounts.

| Gene | Counts per million | Relative to Tbp | Hprt | Polr2a | Ppia |
|---|---:|---:|---:|---:|---:|
| Eda2r | +1.68 | +1.21 | +0.68 | −0.11 | +0.90 |
| Map3k14 | +0.50 | +0.06 | −0.47 | −1.22 | −0.27 |
| Nfkb2 | +1.01 | +0.54 | +0.02 | −0.78 | +0.23 |
| Relb | +0.16 | −0.30 | −0.82 | −1.62 | −0.60 |
| Eda | +0.90 | +0.44 | −0.08 | −0.87 | +0.12 |
| Uchl1 | +5.01 | +4.47 | +3.93 | +2.98 | +4.12 |
| Sln | +3.55 | +3.05 | +2.51 | +1.71 | +2.76 |

**Post hoc control.** Compared to 200 genes with similar WT detection and abundance, the Eda2r change in detection exceeded 195. Nfkb2 exceeded 179, Map3k14 152, Relb 25. Polr2a exceeded all 200 of its own comparators and Hprt exceeded 196. Normalizing to a changing reference can mask increased abundance. These ranks depend on the matching rule. They carry no formal significance or guarantee of specificity. Spike-ins or another absolute measure would address a question that these relative quantities cannot.

**Impact 5/10, potential 7.** Moderate confidence in the small conditional excess for this sample and definition. Low confidence that any of the ratios measure activity. For work on persistent signaling, prioritize matched receptor protein, NIK, p100/p52 and nuclear localization after AR lowering alongside muscle-state measurements. A reproducible difference in signaling with matched target engagement and recovery would raise the score.

## P59f · A concentration of molecules in one mouse recurs in different genes

**Observed 16:39, follow-up 17:06–17:14.** One mutant accounts for 575 of 656 Uchl1 molecules among nuclei expressing multiple structural muscle genes. One WT accounts for 243 of 259 Sln and 173 of 186 Chrng. Unique molecular identifiers (UMIs) here approximate captured RNA molecules.

| Contribution of the same mouse | All retained nuclei | Structural gate | Stringent muscle, excluding MTJ |
|---|---:|---:|---:|
| Mutant 3, Uchl1 | 601/700 | 575/656 | 234/264 |
| WT 2, Sln | 255/272 | 243/259 | 160/175 |
| WT 2, Chrng | 179/193 | 173/186 | 61/73 |

This concentration survives removing MTJ-like nuclei. The number of nuclei and their RNA yield vary. After balancing capture bins in the stringent gate, mutant Uchl1 abundance was 2.11, 0.60 and 24.20 counts per million versus WT 0.13, 0.68 and 0.02. Two observations overlap across arms. Sln was 14.67, 27.25 and 71.76 in mutants versus 0.74, 8.31 and 0.64. In WT 2, 10 muscle nuclei were positive for Sln and Chrng together versus 8.00 expected. In mutant 3, 119 were positive for Uchl1 and Ankrd1 versus 92.74 expected, while Uchl1 and Sln gave 104 versus 105.34. These observations motivated the comparisons.

In broad mutant classifications, the MTJ group contributed about 7% of all UMIs, 41% of Uchl1, 20% of Eda2r and 59% of Ankrd1. In the different 113Q-myo group those figures were 51%, 17%, 56% and 13%. The same reference marker can be enriched in a small group yet be more abundant elsewhere.

**Impact 5/10.** High confidence in concentration within the deposited files, low in its cause. Muscle investigators should inspect animal-level counts, tissue orientation, ambient RNA and fiber state before interpreting these as generalized effects. Muscle damage or focal loss of nerve supply in a WT sample is one hypothesis. The RNA counts cannot diagnose it. Potential 7 if paired localization and treated animals distinguish a reversible, localized program from generalized muscle remodeling.

## P59i · Directional controls survive the file mismatch

**Prediction 16:46, result 16:48, rechecked 17:14.** We forecast ≥45 of 60 pooled and ≥8 of 9 equal-mouse signs. Across eight filters, all **60** pooled and **nine** equal-mouse detection directions forced by the [supplementary tables](README.md) were recovered. Under the default filter, 59/60 pooled contrasts fell inside the calculated intervals. Pax2 was +10.18 points against an upper bound of +9.83. Its 916 detections fit the published 910–934 interval. Using the published denominators with the same positive counts gives +9.46 points. Eda2r had 3,173 positive nuclei against the published range 3,064–3,089. Thus directions can survive a changed barcode set. Agreement on signs cannot recover exact cluster membership.

**Impact 3/10.** High confidence as an internal quality check for reanalysts. The selection and verification use different summaries from the same animals. Test generalization in a separate study.

## P59j · How many nuclei actually come from the muscle–tendon junction?

**16:53 observation, 16:54 repair hypothesis, 17:10 and 17:12 tests.** Animal 3 supplies 79% of the mutant MTJ cluster in the [recovered table](README.md). The main classifier, which withholds all study targets including Col22a1, labels 351 nuclei from that animal MTJ-like. Of these, **304 have no detected Col22a1**, despite a higher median RNA depth than the 47 positives (5,341 vs 4,182 UMIs). Those 304 contribute 220 of 252 Uchl1 and 471 of 531 Eda2r UMIs in that assigned group. A different graph using other genes assigns 111 of the 304 to MTJ, 124 to 113Q-myo and 41 to Ckm-hi. Even 28 of the 47 positive nuclei lose their MTJ label. Rare-group undercalling is plausible.

| Percentage of structural muscle nuclei | Mutant 1 | Mutant 2 | Mutant 3 |
|---|---:|---:|---:|
| MTJ, main classifier | 2.00 | 2.52 | **11.41** |
| Same call plus Col22a1 detection | 1.25 | 1.22 | **1.55** |
| Col22a1 detection regardless of class | 7.38 | 4.72 | 4.04 |
| Top 1% by independent Kim MTJ-A genes | 1.19 | 1.22 | 1.12 |
| Top 1% by independent Petrany MTJ genes | 1.44 | 1.14 | 0.89 |

The denominator above differs from the paper’s all-nuclei denominator. The apparent extreme among structural nuclei largely vanishes with sharper definitions at ≤10% mitochondrial RNA. Relaxing to ≤20% brings some disparity back, even with Col22a1 required. The labels remain sensitive to quality and classifier choice.

**Test of an alternative.** Match each of the 47 positive structural MTJ calls to a negative one in the same animal on residual depth, complexity and mitochondrial fraction. There are 39 distinct matches. The positives are higher for all 19 held-out [Kim MTJ-A](https://pmc.ncbi.nlm.nih.gov/articles/PMC7732842/) genes and 195/243 [Petrany MTJ](https://pmc.ncbi.nlm.nih.gov/articles/PMC7733460/) genes by aggregate normalized counts. Mean standardized differences are +1.04 and +0.38, respectively. For a 111-gene muscle repair panel, the difference is +0.05. The predicted selective elevation of the repair panel in the negatives **failed**. The negative group still has higher average MTJ-A and repair scores than other matched structural muscle nuclei (+0.21 and +0.11). A mixture remains possible.

[Karlsen et al., abstract](https://pubmed.ncbi.nlm.nih.gov/36924352/) describe four human junctional subclusters, two lacking COL22A1. The human tissue and species differ. The result supplies a direct warning against discarding all marker-negative calls. Seven held-out mouse counterparts to the eight human protein markers give +0.31 in the positive-versus-negative match. Neither position nor injury was measured here.

**Impact 5/10.** Moderate confidence that the outlying fraction depends on the label. Low confidence in its anatomical meaning. Record muscle region at dissection. Compare junctional and mid-belly sections from the same animals with several markers and a measure of injury. Potential 7 if that explains treatment-dependent variation in a candidate muscle readout.
