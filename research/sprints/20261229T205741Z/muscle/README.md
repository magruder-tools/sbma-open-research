# Can low receptor RNA explain the persistent sarcolipin signal?

**Exploratory analysis, 29 December 2026.** [Previous forecasts](../../20261227T035437Z/reversal/ar-plan.md) · [Measurement plan](plan.md) · [Diet, survival and external checks](diet.md) · [Reproduction](methods.md)

**The simplest explanation looks less likely.** In one experiment, mice lacking normal androgen receptor in muscle fibers had very little receptor RNA, but modest sarcolipin RNA relative to either calcium pump. In another, older mice with the SBMA mutation had comparably low receptor RNA after treatment and still had very high sarcolipin relative to both pumps. Age, tissue, genetic background, cell mixture, exposure history and residual protein all differ. This comparison narrows a hypothesis. It does not identify the cause.

## M1 · Return to an earlier prediction

We predicted that loss of ordinary muscle androgen receptor (AR) alone would fail to reproduce simultaneous tenfold elevation of Sln relative to both Atp2a1 and Atp2a2. The prediction held. In [Ghaibour et al.](https://doi.org/10.1002/jcsm.13251), [GSE216372](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE216372), gastrocnemius at nine weeks, four myofiber AR knockouts versus four controls, the authors' normalized expression gives Ar **0.082×**, Sln **1.45×**, Atp2a1 **0.93×** and Atp2a2 **1.26×**. The workbook's adjusted P for Sln is 0.642. No new differential expression model was fitted.

| Normalized group means | Ratio change | Delete one per group, range | KO above control |
|---|---:|---:|---:|
| Sln / Atp2a1 | 1.56× | 1.20–2.44 | 12/16 pairs |
| Sln / Atp2a2 | 1.15× | 0.86–1.45 | 9/16 |
| Sln / Chrng | 1.14× | 0.83–1.62 | 7/16 |

The same animals recur in several comparisons. The ranges indicate sensitivity, not uncertainty intervals. Chrng is sparse. [Counts and fitted values](results/loss_counts.csv) · [Scales](results/loss_signals.csv) · [Ratios](results/loss_ratios.csv)

## M2 · A comparison prompted by the data

We noticed similar Ar RNA reductions calculated in different ways. We then [specified](bridge-plan.md) and applied a common calculation to the knockout and to [Kuo et al.](https://insight.jci.org/articles/view/203215), [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395). Kuo's AR113Q mice received an AR-targeted antisense oligonucleotide (ASO) from week 26 to 52. The tissue is tibialis anterior. Each group has four animals. The comparator for the treated animals below is the same study's wild type. [Earlier treatment analysis](../../20261227T035437Z/reversal/)

| Relative to own controls | Ordinary receptor knockout | Treated AR113Q |
|---|---:|---:|
| Ar RNA | 0.081× | 0.084× |
| Ar / Atp2a2 | 0.061× | 0.062× |
| Sln | 1.45× | 18.84× |
| Sln / Atp2a1 | 1.56× | 23.11× |
| Sln / Atp2a2 | 1.10× | 13.87× |

These are geometric means with median-of-ratios scaling. Arithmetic counts per million give Ar **0.083× vs 0.114×**. The exact match depends on normalization. Equal bulk RNA would not imply equal AR protein, effect on signaling, prior damage or recovery potential. Knockout in myofibers leaves other cell types. These are RNA ratios, with no measurement of protein stoichiometry, pump function or calcium handling. [Full estimates and omissions](results/matched.csv)

### How unusual is this difference?

Among 12,299 matched genes with at least ten counts or expected counts in all 20 libraries, Sln ranks **first by positive difference and fourth by absolute difference** between the two log₂ gaps. It also ranks first by positive gap within the treated-vs-WT comparison alone. A high residual after treatment can coexist with a decrease relative to untreated mutants. The log₂ difference of 3.70 is descriptive. Genome-wide rank correlation of the two contrasts is weak (0.098). In 1,408 of 4,900 pairs of balanced label allocations the absolute correlation is at least that large. The grid is a reference, not a calibrated treatment test.

We [tried to displace Sln](rank-plan.md). Using only the 16 directly compared libraries, the ≥10 filter retains 12,316 rows and Sln stays first. Allowing every positive count drops it to sixth among 14,811. Adding 0.1 to include near-zero and zero entries puts it at 367/48,045. A strict minimum of 25 removes Sln because a control has 20. With the initial filter held fixed, its positive rank is 1–6 across 256 ways of dropping one mouse per group, first in 178. Selection and a small control denominator matter. [Filter audit](results/rank_filters.csv) · [Omissions](results/rank_omit.csv) · [Background](results/outliers.csv) · [Correlation grid](results/rank_correlations.csv)

### A strong response can be shared

We examined 35 contrasts from 13 accessions, with overlapping controls. The table uses the *within-comparison* positive rank of Sln by log₂ change in arithmetic mean CPM or scaled coverage. It requires positive signal in every relevant library and the shared knockout mapping. It does not rank the difference from knockout. Do not compare rank 2 to rank 3 as if the reference sets or tissues were identical.

| Comparison | Sln rank / eligible |
|---|---:|
| AR113Q vs WT at 5 weeks | 426 / 15,428 |
| At 26 weeks | 2 / 14,504 |
| At 52 weeks | 2 / 14,490 |
| Treated AR113Q vs WT at 52 weeks | 3 / 14,411 |
| Denervation, day 14, SRP196460 | 5 / 15,816 |
| Denervation, day 21, tibialis, GSE217928 | 3 / 15,044 |
| R6/2 Huntington model, GSE329198 | 2 / 14,634 |
| SCA1 model, GSE329198 | 11 / 14,445 |

The specificity argument weakens. High Sln remains a candidate readout of a shared muscle state. A useful next comparison would relate the signal to measured muscle function and innervation in already collected, stage-matched specimens. Whether the response is harmful, adaptive or incidental remains open. [All ranks and alternative cutoffs](results/external_ranks.csv) · [Prior label concerns](../../20261218T014001Z/muscle/M05.md)

## M3 · A repeated probe can look quantitative at the detection floor

The [acute receptor overexpression experiment](https://pmc.ncbi.nlm.nih.gov/articles/PMC4341878/) in female mice ([GSE61886](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE61886)) does **not resolve the Sln question**. We matched all 15 sample files to the physical spot for Sln (UT25318). The published matrix has 12 finite values, with the three day-3 transgenics missing. The sample-channel foreground median is zero in every raw file. The reference-channel net median is zero in every file. Neither channel supports a reliable ratio. An exact transcript match does not fix that problem.

The Chrng and Eda2r probes also fail the two-channel background check. All 15 Atp2a1 spots contain some saturated pixels, and the probe has an additional reverse-strand sequence match. RNA for Pla2g4b cannot be singled out by either array's labeled probe because both match Gm28042 as well. Gask1b-as1 lacks an identified specific counterpart here. These data cannot independently confirm the two [human culture leads](../../20261227T035437Z/lines/). No biological absence is inferred. [Probe identities](results/probe_hits.csv) · [Arm support](results/array_support.csv) · [Raw evidence](results/array_values.csv)

The second forecast, that the normal-diet AR113Q mice would be high relative to both pumps, also held. The [diet analysis](diet.md) shows why inferring recovery requires a separate test.
