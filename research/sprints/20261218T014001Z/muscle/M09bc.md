# M09b–c · What does the muscle RNA shift resemble?

**AI-assisted preliminary analysis of public mouse data · 18 December 2026 UTC.** [Index](README.md) · [Forecasts and failed tests](forecasts.md) · [Methods and replay](M09bc-methods.md)

**Four common markers rose at least as strongly after acute muscle injury as after loss of nerve input.** A second set of genes distinguished these experimental conditions in whole muscle. It barely moved in the disputed treatment comparison in [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539). These results change how we would interpret the earlier [denervation score](README.md#m02--denervation-like-rna-fell-the-ar-deletion-comparison-was-fragile).

The comparison here uses the five libraries labeled as treated AR100Q mice (T) and three labeled as AR100Q disease controls (D) in [Prakasam et al., Fig. 7](https://doi.org/10.1038/s41467-023-36186-9). The [questionable WT libraries](M05.md) play no part. [M06](M06.md) found striking disease-like changes in T versus D and [M09a](M09a.md) showed that these extended to equal-width transcript ends. Neither study establishes how much nerve input these muscles retained or verifies which animals supplied the RNA.

## M09c · Denervation and early regeneration share a large signal

**04:26 UTC locked panels and first review, 04:29–04:32 follow-up.** The combination of Myog, Ncam1, Chrng and Runx1 has biological precedent. A [cachexia study, Fig. 3D](https://doi.org/10.1016/j.celrep.2024.114587), identifies them in a denervation-associated cluster and discusses their expression in developing muscle. We asked how well their signal distinguishes perturbations in bulk RNA. Results below compare study arms and use log2 units.

![Four conventional markers rose in both denervation and early injury. The new panel comparison changed little for nominal treatment versus disease.](results/state_markers.svg)

For the primary comparison, we selected 25 genes consistently induced by prolonged surgical denervation and 25 more strongly induced at five days after injury. We chose the genes in [SRP196460](https://doi.org/10.1038/s41597-019-0185-4) and [GSE313229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313229), omitting earlier panels. Subtracting the injury signal from the denervation signal gives the right-hand plot. The conventional markers on the left were a **follow-up**, partly informed by earlier work. Each set is measured relative to the same 100 stable reference genes. Those reference genes cancel in the right-hand plot.

| Held-out test | Libraries | Four markers | New difference | Predicted change in difference |
|---|---:|---:|---:|---|
| [Denervation, day 14](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627) | 7 vs 8 | +4.50 | +1.78 | Above +1, met |
| [Denervation, day 21](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217928) | 4 vs 4 | +5.75 | +1.30 | Above +1, met |
| [Acute injury, day 4](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261089) | 4 vs 3 | +5.84 | −3.53 | Below −1, met |
| Same injury study, day 7 | 4 vs same 3 | +3.84 | −2.19 | Below −1, met |
| Nominal T vs D | 5 vs 3 | **+3.31** | **+0.04** | Above +1, failed |
| [Cancer cachexia vs fasting](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE272083) | 3 vs 3 | +0.16 | −0.33 | Positive, failed |

* T versus D gave only +0.22 for the denervation panel and +0.18 for the injury panel. Omitting a single library moved their difference to between −0.03 and +0.10. Of all 56 label allocations, 46 were at least as extreme in absolute value. Exchangeability is uncertain. Changing panel size or offset gave −0.01 to +0.34. A small difference here can miss a mixed or distinct state. It cannot show that these muscles were normally innervated. [Primary results](results/state_effects.csv) · [Sensitivity](results/state_sensitivity.csv)
* At 11 weeks, AR100Q versus WT in [GSE166655](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166655) and [GSE185977](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185977) gave +0.28 and +0.37, both positive as predicted. The four-marker score rose much more (+3.94 and +3.73). At 8 weeks, these changes were +0.19 and +0.74. The studies differ in age, tissue and protocols. [Marker changes](results/state_conventional.csv)
* **Specificity failed.** Fasting reached +1.21 on the new difference, above the calibration target for denervation. The direction for cachexia versus fasting reversed with 10 genes per side. Isolated extensor digitorum longus fibers gave +0.33 after denervation, much smaller than whole tibialis anterior in the same study. Injury-associated immune cells, muscle location and timing matter. Acute injury can itself disrupt neuromuscular contacts. The test separates some experimental contexts, with no direct estimate of nerve loss.
* **Revision to M01 and M02 at 04:32 UTC.** The earlier M02 denervation score rose by +4.30, +2.94 and +0.54 at days 4, 7 and 14 of injury. Day 5 in a second injury study gave +4.34 and +4.40 under two diets. A per-million version of the Chrng/Chrne log ratio rose by +9.33 at day 4, sensitive to small counts and the offset. In [52-week AR113Q mice](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), the earlier denervation score fell by 0.36 under ASO while the new difference rose by 0.18. These effects can coexist. The decrease in the earlier RNA score alone gives weak evidence about reinnervation. [Earlier panel check](results/state_previous.csv)

**Impact 5/10 today.** Researchers selecting an SBMA muscle readout could include injury and fasting controls and measure innervation and myofiber regeneration independently in the same tissue. High confidence in the numerical overlap, moderate in its relevance to choosing assays and low in any inference about which mechanism drove T versus D. **Potential 7/10** if paired RNA, histology and functional measures in separate, verified SBMA cohorts identify which signals track motor input across stages.

## M09b · How unusual is the loss of muscle-associated RNA?

**04:28–04:29 UTC.** We asked how much access to limb muscle references improves prediction of a group's RNA on held-out chromosomes. For example, T's prediction error fell from 0.101 to 0.070, a 30.7% reduction. This percentage measures **predictive gain**. It has no direct interpretation as the fraction of muscle tissue. A second measure sums 100 muscle-associated genes as a share of the comparable expression set. Both measures fall as a muscle loses its mature RNA profile, for many possible reasons.

| Group median profile | Gain | Share for 100 genes |
|---|---:|---:|
| GSE193539 D | 94.4% | 16.16% |
| GSE193539 T | **30.7%** | **4.30%** |
| [AR100Q, 8 weeks](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480) | 70.2% | 7.76% |
| Surgical denervation, days 1, 3 and 7 | 83.1%, 64.8%, 62.7% | 10.1%, 8.1%, 8.5% |
| Surgical denervation, day 90 | 45.9% | 6.55% |
| Injury, day 5, freely fed | 71.5% | 11.4% |
| [mdx/mTR dystrophy](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE127929) | 90.3% | 14.8% |

[All group medians and individual ranges](results/severity_profiles.csv) · [Within-study differences](results/severity_effects.csv)

**A miss and two exclusions.** T lay below all assessable group medians, including all early denervation comparisons as predicted. The closest prolonged denervation, dystrophy or injury comparison missed the proposed 15 percentage point window by only 0.22 points. The cutoff result is sensitive to the analysis. With a different fitting method and shared genes, day 90 came within 12.75 points. Gains ranged from about 66% to 98% even among control groups. Disease severity, library preparation, muscle type and sample composition all remain possible explanations.

The two 11-week AR100Q studies mapped 88.4% and 86.5% of the fixed genes. Both missed the 90% cutoff. In a **post hoc** repeat on the same 10,210 genes for every study, T gained 21.5%, versus 34.0% and 35.9% for the two AR100Q disease comparators. D gained 84.9%, near 85.3% and 85.7% for their WT groups. This proximity makes an advanced muscle disease state plausible for T and warrants checking the comparator labels. The studies can share technical features and [GSE185977 has conflicting tissue labels](M05.md#m05a--conflicting-treatment-and-muscle-labels). Such comparisons cannot establish genotype, relabel the groups or determine whether treatment helped. [Common denominator and alternate estimator](results/severity_common.csv)

**Impact 4/10 today.** This further characterizes the same sample concern as M05b, with high confidence in the within-study difference and low confidence in the reason for it. The next decision is whether the RNA can support treatment claims. Reconcile the archived specimen, genotype and treatment key with independently recorded tissue and function before using this comparison to prioritize mechanisms. **Potential 6/10** if verified samples resolve whether the profile tracks disease stage, sampling or the intervention.
