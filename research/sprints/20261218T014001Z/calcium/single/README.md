# A third fiber state can reverse the inference from two calcium markers

**P62a–f · 18 Dec 2026, 18:51–19:15 UTC · AI-assisted and preliminary**  
[SBMA tissue data](../README.md) · [Two-profile argument](../mixture.md) · [Independent fiber pools](../reference.md) · [Source audit, math and code](methods.md)

**Change one thing in the next human SBMA muscle study.** Separate fast IIa-like fibers from fibers with more of the faster myosin MYH1, including hybrids. Counting just fast versus slow can hide an important distinction. In publicly deposited human muscle RNA, the regulator sarcolipin (SLN) peaks in IIa-like fibers, while its pump ATP2A1 increases further toward IIx. Reweighting these fast states can produce **higher SLN and lower ATP2A1** with no change within either state. Whether this happens at protein level in SBMA is unknown. We found no measurement of both proteins in these single-fiber datasets.

![Paired differences in healthy adults. Changing the comparison state reverses both the ATP2A1 and ratio comparisons.](choice.svg)

## How this changes the earlier result

At 18:33 [P61r](../mixture.md) found that two markers both increasing with a single fast-fiber fraction cannot easily explain the opposite orders in [an SBMA biopsy protein panel](../README.md). That mathematical result still holds. **Two fixed fiber profiles are too restrictive as a default biological explanation.** In 11 people with all three RNA-defined states, every IIa-like pool has more SLN and less ATP2A1 than the same person's IIx-like pool. In all 14 people with sufficient fast fibers for a continuous test, the two RNAs have opposite associations with the share of MYH1 among fast myosins.

We also found a quantitative limit to this explanation. A small reweighting of these healthy RNA profiles can plausibly give the **signs**. Even extreme reweighting gives modest fold changes under the assumptions below. That leaves a substantive reason to measure both proteins with the same reference, alongside myosin class, fiber area, nerve supply and relaxation. An apparent rise in SLN relative to just one pump can reflect the **pump**.

## P62a–b · The part that replicated

[Moreno-Justicia et al., 2025, Figs. 1 and 4 and Supplementary Datasets 1–4, 9–12 and 28–29](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839989/) provide two human vastus lateralis series. The investigators already compared fast and slow clusters using participant-level summaries. Their analysis repository already lists [SLN in a fast transcript set](https://github.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/blob/27775ef6584276ac6ef5508c19a1015ba5063602/data/figure_4/Transcriptome-only_fast.csv). The resource describes variation beyond standard myosin categories and cautions against treating human IIx as a distinct homogeneous class. We use **IIx-like** to mean high relative MYH1 RNA, including the possibility of a transitional state.

* We predicted that the [paired-pool findings](../reference.md) would carry over. With the study's own aggregate counts, all 14 participant pairs have higher SLN and ATP2A1 in fast pools, with a larger change in ATP2A1. Our mean within-person log₂ CPM differences are +1.27 for SLN, +4.34 for ATP2A1 and −3.98 for ATP2A2. Dataset 11 reports corresponding slow vs fast estimates −1.31, −4.39, +3.94 on the authors' model scale. These are two analyses of one study.
* We then reclassified **925 fibers from 14 participants**, using a share of at least 80% of MYH7, MYH2 and MYH1 UMI counts combined, with no pump or inhibitor genes in the classifier. There were 333 I-like, 374 IIa-like, 82 IIx-like and 136 other fibers. We first pooled counts by person and class, then divided by the retained-gene total and took log₂(CPM + .5). The plot shows paired means and descriptive 95% t intervals. Use participants as the replicates.
* IIa-like versus I-like SLN was +1.43 overall, +1.41 averaging same-visit comparisons within participants, +1.43 on placebo visits alone, and +1.32 using a fast versus slow **troponin** definition. All four gave the predicted sign in 14/14. There were three visits per participant in a histamine-antagonist study. Conditions, visits and thresholds are correlated checks.
* In the **separate** protein series, 974 retained fibers from five men, ATP2A1 was higher in all five IIa-like pools (+1.72), ATP2A2 lower in all five (−4.52). Calnexin (CANX) differed little on average (−.03). This does not test loading in diseased muscle. We found no SLN entry in the raw gene-labeled intensity matrix, the filtered table or the differential protein results. Nondetection cannot establish absence.

## P62c · The part that changed the interpretation

The IIx-like comparison was exploratory. After discovering the SLN direction we predicted higher ATP2A1 in that state before examining the corresponding pump results. The within-fast association and mixture calculations were prompted by this comparison.

| RNA comparison | People | SLN | ATP2A1 | SLN / ATP2A1 |
|---|---:|---:|---:|---:|
| IIa-like vs I-like | 14 | +1.429 | +4.665 | −3.236 |
| IIx-like vs I-like | 11 | +.854 | +5.171 | −4.316 |
| IIx-like vs IIa-like | 11 | −.604 | +.463 | −1.067 |
| Last comparison, ≥3 fibers of each type | 9 | −.604 | +.472 | −1.076 |
| Last comparison, authors' type labels | 11 | −.652 | +.484 | −1.136 |

All units are within-person log₂ differences. The last three rows come from overlapping participants. At 60% and 90% myosin thresholds the two individual gene directions in the IIx vs IIa comparison hold for all 14 and all 9 evaluable participants, respectively. The number available changes. Requiring complete raw-to-filtered sample keys also preserves both signs, in 10/10.

**No discrete IIx class needed.** Among 565 fibers with ≥80% fast myosin RNA, the mean within-person Spearman correlations against MYH1/(MYH1 + MYH2) are −.369 for SLN, +.458 for ATP2A1 and −.521 for their ratio. All three signs hold in each of the 14 participants. In the second series **zero** fibers reached 80% MYH1 by measured protein. We therefore tested a gradient across 465 fast fibers. ATP2A1 protein also increased with MYH1 share, mean correlation +.404 over five men. An alternative analysis using available raw protein intensities and stricter key matching gives +.458 after median scaling, all five positive. The different numbers of fibers matter.

**How far can reweighting go?** We formed one RNA profile per state by averaging donor-specific CPM equally across the 11 participants. With no change within any state and entirely free baseline and final mixtures, we maximized the SLN fold subject to an upper limit on the ATP2A1 fold. A direct enumeration checks the unrestricted linear programs.

| Largest allowed ATP2A1 fold | Maximum SLN fold using the average profiles | Highest maximum among 11 individual profile sets |
|---:|---:|---:|
| 1.00 | 1.70 | 2.31 |
| .80 | 1.54 | 2.11 |
| .50 | 1.17 | 1.58 |
| .287 | .94 | 1.20 |

With no ATP2A1 rise and only 20 percentage points of mixture allowed to change, the first row becomes **1.20 and 1.37**. Weights are fractions of selected RNA signal. The .287 limit echoes the normalized SERCA1 protein fold in the SBMA panel to illustrate an extreme tradeoff. **These RNA bounds cannot be applied to the 5.15-fold SLN protein observation.** The assays, loading controls, overlap, muscles, participants and disease states differ. New or highly heterogeneous cell states can invalidate the bounds even for RNA. With arbitrary individual responses, a rise in one small compartment could also dominate the mean.

## P62e · Where the prediction failed

In the separate [24-sample bulk study](../reference.md), we tried to predict the same patterns using MYH1/MYH2 after accounting for measured percent fast. This test came **after** the analysis of percent fast itself. Partial rank correlations were +.626 with ATP2A1, −.667 with SLN/ATP2A1, **−.005 with SLN** and +.041 with PLN. Omitting one sample at a time leaves the first two signs intact and moves the SLN result between −.084 and +.122. Age adjustment does not restore the predicted relationship. Bulk tissue supports the pump trend, but the individual inhibitor trends did not carry over. A ratio alone would have hidden this failure.

## P62f · A second inhibitor worth measuring

Phospholamban (PLN) shows a weaker distinction than expected between slow and fast pools at protein level. The authors' Dataset 12 estimate for slow vs fast is +.088, adjusted P=.856. [Fajardo et al., Fig. 5D](https://pmc.ncbi.nlm.nih.gov/articles/PMC3865254/) found higher PLN protein in slow than IIa fibers by immunoblot. The small proteomics comparison cannot exclude a class difference. A different contrast stands out **within fast fibers**. As MYH1 share rises, PLN declines by RNA in all 14 people and by processed protein in all five (mean within-donor correlations −.508 and −.485). This follow-up was post hoc.

Using raw protein intensities instead, we observed PLN in 389 of 431 eligible fast fibers. Its detection was less frequent at higher MYH1 fractions. Restricting to detections yielded a mean correlation of −.359 after median scaling, −.456 after rank adjustment for mass spectrometry batch. Allow the 42 missing measurements to occupy **any** strict rank positions among the measured values within each person. The average correlation is then bounded by **−.474 to −.110**. Four of five people must retain the negative sign. The check holds the measured myosin values fixed and cannot address missing myosin or unmeasured fibers.

[Komatsu et al., 2019, abstract](https://pubmed.ncbi.nlm.nih.gov/30806861/) report that mouse denervation increased PLN protein without a matching RNA change. The IIx result was particularly marked. In that setting, a healthy RNA fingerprint may fail precisely where regulation is most interesting.

## What to measure next

Study human SBMA alongside age-, activity-, site- and handling-matched controls **and** non-SBMA denervation controls. Quantify SLN by two validated methods if possible, both pump isoforms, PLN and its regulatory state. Use the same biopsy and linear protein denominator. Record continuous fast-myosin composition, fiber area, innervation, hybrid status and location. Compare effects between people within each state. Report raw components alongside ratios and directly measure calcium uptake and relaxation. A change explained entirely by the measured mixture would weaken a cell-intrinsic SBMA claim. A residual shift linked to physiology across independent biopsies would change the research priority.

| ID | Judgment today | Confidence and use |
|---|---:|---|
| P62a–b | 5/10 each | High for tested human RNA directions. Select comparative assays and participant units. |
| P62c | 6/10 | High for observed directions and conditional bounds, low for explaining SBMA. Avoid two-state adjustment alone. Potential 8 if paired disease protein and physiological data distinguish mechanisms. |
| [P62d](methods.md) | 4/10 | High for released-file checks. Verify inclusion and use exact sample keys. |
| P62e | 5/10 | Moderate. Do not infer higher inhibitor expression from a bulk ratio. |
| P62f | 5/10 | Moderate for this protein gradient, low for disease transfer. Potential 7 if protein measurements explain pump function within state. |

No clinical efficacy or intervention recommendation follows from these analyses.
