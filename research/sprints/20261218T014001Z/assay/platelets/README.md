# Why do platelet-associated proteins disagree between SBMA screens?

AI-assisted, preliminary · 18 December 2026 UTC · [Start with the blood-count comparison](../counts/) · [Source tables and rerun](methods.md)

**Research decision.** Before interpreting which blood markers fail to replicate, ask for blood counts **and** sample-processing records in cases and controls within each site. Two externally studied platelet-related variants pick out 568 protein assays. In 472 the NIH case–control difference is positive and the UCL difference negative. In seven it is the other way round. The pattern persists away from the statistically selected proteins.

This is an association **across assays**. We do not know the genotypes, counts or actual handling histories of the people supplying the SBMA samples. We have no evidence that a platelet variant causes SBMA. The results suggest a way to test a potential source of divergent estimates.

## R17a | A forecast using an independent protein list

[Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/) report that many plasma protein associations at ARHGEF3 weaken when blood counts are included in the model. [Pietzner et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7744536/), Discussion, had already proposed that platelet count or activation could alter proteins released into plasma during preparation.

**Forecast 11:43, result 11:51.** Having seen the [R16 association](../counts/), we predicted that UK Biobank (UKB) hits for rs1354034 would include at least four of six opposite-direction joint SBMA hits and at most four of 40 same-direction hits. We expected a larger NIH minus UCL gap in the group whose associations weaken after blood-count adjustment and a positive correlation with effects oriented to higher platelet count.

**Four of six versus zero of 40.** All 14,287 UKB discovery hits join to the count sensitivity table on variant and Olink ID with identical unadjusted coefficients and reported significance. Of 444 at rs1354034, 443 match our SBMA screen. For each target the gap subtracts UCL’s case-minus-control log₂ difference from NIH’s. A larger gap can occur even when the sites agree on sign.

| Group after adding blood measures to the UKB model | Assays | NIH positive and UCL negative | Positive gap | Median gap |
|---|---:|---:|---:|---:|
| All matched | 443 | 371 | 432 | +.941 |
| Remain significant | 95 | 67 | 90 | +.483 |
| Lose discovery significance | 348 | 304 | 342 | +1.052 |
| Of those, also lose nominal significance | 95 | 89 | 95 | +1.199 |

UKB discovery significance here is P < 1.7 × 10⁻¹¹. The last row is nested. Crossing this threshold can reflect power and precision. Loss does not establish mediation in any SBMA sample.

## R17b/e | Two planned regions and a third found in the results

At 11:47, before matching a second list, we expected similar enrichment at ZFPM2. [Akbari et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10439125/) Fig. 6 found differences associated with rs6993770 according to platelet granule localization. The UKB list includes **two of the six and none of the 40**. The union covers five of six and seven of eight when detection filters are removed.

| Opposite-sign target | Passes detection | ARHGEF3 rs1354034 | ZFPM2 rs6993770 | Chromosome 7, added later |
|---|---|---:|---:|---:|
| HGS | Yes | 6558 | — | 6559 |
| HHEX | Yes | — | 6562 | — |
| NUDT5 | Yes | 9737 | — | — |
| OTUD7B | Yes | 9862 | 9863 | — |
| SSNA1 | Yes | 12663 | — | 12664 |
| UFD1 | Yes | — | — | 13859 |
| CDC37 | No | 2485 | — | 2486 |
| NARS1 | No | 9267 | — | — |

Cells give UKB ST9 rows. A dash means no matched published sentinel. The list is truncated by significance and locus selection. No null association can be inferred.

**Post hoc at 11:51–58.** A wider search across all 16 named sentinels with at least 50 discovery targets highlighted rs342298 and rs342293 on chromosome 7. They had 91/91 and 66/68 positive gaps. The latter was in a [published platelet volume list](https://pmc.ncbi.nlm.nih.gov/articles/PMC3335296/#T1). The former covered UFD1. In the 1000 Genomes phase 3 European reference these markers have reported r² = 1. We counted them as one region. A systematic search also found rs342296 at that threshold. The three chromosome 7 entries together cover 177 targets with 175 positive gaps.

### How dependent is this on selecting hits?

**12:01–03.** Here are the results for membership in the three regions, using r² = 1 proxies throughout. The right pair of columns excludes **every assay** with adjusted P < .05 at either SBMA site. These are the same sites throughout.

| Regions marking the target | Positive gap / assays | Median gap | Positive gap / nonsignificant at both sites | Median gap |
|---|---:|---:|---:|---:|
| 0 | 1,599/2,309 | +.172 | 1,403/2,069 | +.145 |
| 1 | 333/349 | +.792 | 220/236 | +.598 |
| 2 | 212/214 | +1.018 | 123/125 | +.694 |
| 3 | 41/42 | +1.298 | 24/25 | +.942 |

A direct name-based XML join confirmed 586 positive gaps among 605, including 502 in the NIH-positive, UCL-negative quadrant and seven in reverse. All eight opposite-sign joint hits and none of the 43 same-sign joint hits are marked. **The third region was found after inspecting the results.** This perfect split is exploratory. Some 386 of 605 did not reach significance at either SBMA site. Their median gap was +.650. Keeping only the initial two variants gives 347 positive gaps among 365 such assays.

## What argues against a simple platelet explanation?

**R17c · 11:57–12:01.** Extending the analysis to *every* platelet count or volume sentinel in Gieger Table 1 weakened it. With exact rsIDs, the 288 additional targets outside the two original lists had median gap +.179 and 101/288 were higher in NIH cases and lower in UCL cases. Including perfect proxies across all 81 unique sentinel names still gives +.165 for the 281 outside the three highlighted regions and adds two concordant hits, CA3 and RGMA. In comparison, the common discovery sentinels rs186021206 and rs2519093 (ABO) had 151/309 and 25/64 positive gaps. General pleiotropy alone is a weak explanation. See [all sentinels](sentinels.csv).

**R17d · 11:57.** The proposed granule explanation fared poorly. In [Sims et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC7582559/) Table 3.6, 67 proteins depleted in platelets of people with gray platelet syndrome matched. Among 36 labeled as alpha-granule proteins, 19 were marked by ZFPM2. But the median gap was only +.287 versus +.542 in other platelet proteins. A different [releasate study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7328343/) yielded a median of +.202 across 83 matches. None of the six was on those matched deficiency or release lists. For 924 matches with a copy-number estimate per platelet, its rank correlation with the gap was +.131, falling to −.021 with assay covariates. These lists are incomplete and the disease and activation experiments differ. Akbari also used a gray platelet syndrome comparison, so the granule sources are related.

**R17g · 12:03.** The forecast on signed effects held for ARHGEF3 but failed to generalize. Oriented to the allele increasing platelet count, correlations with the gap were +.201 and +.300 using UKB discovery and replication estimates for ARHGEF3. For ZFPM2 they were **−.223 and −.317**. Restricting ARHGEF3 to its 398 positive discovery effects gave just +.001 for discovery and +.132 for replication. Selection, different platelet properties and unequal handling response can separate list membership from the magnitude of a signed effect.

**R17f · 12:02.** A [conditional scale calculation](methods.md#how-large-a-blood-count-difference) suggests ordinary modest count differences would struggle to explain the six NIH point estimates in full. Its simultaneous uncertainty bounds include zero for all six. Transfer of the variance model is unverified. The relationship need not follow routine counts if cells are damaged during preparation.

## What would change our interpretation?

**R17a/b 7/10, R17c/d/g 6/10, R17e 6/10 after the proxy check, R17f 5/10.** High confidence in table recovery and marked differences across these lists. Low confidence about the mechanism. Potential 8/10 if prospectively balanced handling changes which targets replicate. A case-specific biological effect on blood cells, age or severity differences, an extreme draw, tube type, plate or normalization could all contribute. The experiments and lists reuse the same SBMA estimates and share many targets. Hundreds of proteins do not supply hundreds of independent observations.

The smallest decisive check is a blinded, site-stratified comparison of processing times, platelet counts, visible and measured hemolysis, storage and plate allocation **by case status**. On a new draw, compare the same blood processed promptly versus under the documented local routine, with repeat aliquots assigned independently of case and site. Test the initial two lists separately from the exploratory third region. A site difference that survives balanced handling with stable blood counts would favor biological or other measurement explanations. Check [assays with small cell contributions](../counts/) alongside the discordant ones. No empirical subtraction of a platelet score is justified.
