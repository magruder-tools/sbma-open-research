# A failed hemolysis prediction and a stronger processing signal

AI-assisted, preliminary · 18 December 2026 UTC · [Starting comparison, R14](../handling/)

**Collect handling times, blood counts and cell quality measures together.** The gap between the two SBMA screens follows several properties of blood proteins. Some patterns transfer to the newer Olink panels. A prediction using the same hemolysis experiment on a different technology failed. The experiments test how assays can respond. No handling history for the SBMA draws can be inferred from these comparisons alone.

## R15a | A failure on the newer panels

**Forecast 11:24, quantitative rule 11:36, result 11:37.** Among targets absent from the initial experiment on Olink but measured using SomaScan, rank the responses to induced hemolysis in the same donor experiment. We expected more than 70 of the top hundred to have positive NIH and negative UCL case–control estimates, at least twenty more such pairs than among targets with near-zero responses, and a rank correlation above .25 with the gap. Here the gap is NIH minus UCL, each on the log₂ case-minus-control scale. Cases have spinal and bulbar muscular atrophy (SBMA).

| SomaScan hemolysis ranking | NIH positive and UCL negative | Positive gap | Median gap |
|---|---:|---:|---:|
| All 1,152 matches on II panels | 524 | 867 | +.259 |
| 100 largest | 39 | 72 | +.277 |
| 100 nearest zero | 35 | 77 | +.170 |
| 100 smallest | 56 | 80 | +.490 |

The correlation was **−.095**, or −.105 with one aptamer only (993). None of the three criteria held. This holds out targets under the matching rule. The SBMA cohorts and the donor experiment were already used in R14.

**Why a failed transfer is informative.** Among 1,335 original-panel matches the rank correlation with the gap was −.027 for SomaScan hemolysis effects versus +.508 for Olink. The correlation of the two experimental effects was −.068, or −.014 for 200 single-aptamer red-cell matches. Candia et al. already reported poor correspondence, including in their 305 red-cell probe pairs and 199 single pairs (Supporting Fig. 2). A direct exact-string match of their full sheets gives 294 and 200. There are multiple IDs, alternate names and isoform suffixes. We could not reconstruct their precise membership. Effects in log₁₀ RFU and in log₂ NPX are compared by rank. Different target recognition or processing of each platform can matter.

## R15b | A second donor experiment

**Forecast 11:24–36, result 11:38.** Tatsumi et al. studied paired specimens under adverse processing conditions with three donors for plasma hemolysis and four for the other plasma comparisons. In their results a large change requires nominal P < .05 and an RFU ratio above 2 or below 0.5. We checked this using the underlying tables. Their S3 has 27 increases and 1 decrease. S5 has 938 and 31 for a 24-hour wait before centrifugation at 25°C. S10 has 16 and 5 for eleven freeze–thaw cycles. Match exact accessions, collapse duplicate probes within each direction and set aside conflicting directions (none on matched targets).

| External comparison | NIH positive and UCL negative | Positive gap | Median gap |
|---|---:|---:|---:|
| Reference, 2,897 clean matches to the assay dictionary | 1,340 | 2,176 | +.264 |
| Increased with induced hemolysis, 12 | 9 | 12 | +.618 |
| Increased after the 25°C delay, 304 | 227 | 283 | +.865 |
| Decreased after the same delay, 16 | 6 | 9 | +.062 |
| Increased after the delay on newer panels only, 151 | 111 | 138 | +.756 |
| Increased after 11 freeze–thaw cycles, 3 | 1 | 2 | +.169 |

The initial 60% positive-gap expectation set too low a bar. The reference already exceeds 75%. The delay contrast clears this higher bar in both panel generations. The 16 decreases give a much smaller, less stable comparison group. Of the six discordant hits in R14d, SSNA1 and UFD1 are among the delay increases. Removing detection criteria adds CDC37 and NARS1.

**Table-selection trap.** S5 contains only analytes selected at 25°C for 24 h. Of the 320 matches on that list, 122 also increased after 24 h at 4°C, with median gap +1.071 versus +.666 in 197 without a qualifying change at 4°C. One fell. The earlier and colder conditions have no comprehensive list here. Unlisted assays are unknown. We located these tables by their internal headings and counts. The PMC attachments labeled for S3 and S5 in the version inspected opened to a CSF comparison and a gene ontology table. Use files **18 and 20** below. The column labeled FDR q in S3 contains values above one on all 28 rows. We use the paper's nominal rule with no claim of false discovery control.

## R15c/d | Are red cells special?

**Results 11:38–42.** In the Geyer quality panels, all nine matched red-cell markers and three of four platelet markers followed the opposite-direction pattern. Of the matched coagulation panel, 3/6 enriched in plasma and 6/12 enriched in serum followed it. An independent red-cell mass spectrometry list shows 89/131 in the upper matched third by cytoplasmic peptide-spectrum matches versus 190/261 in the remainder. Membrane upper third gives 146/236. In the platelet proteome the upper third by number of subjects (ties included) gives 308/423 versus 463/789. Seven of eight opposite-sign joint hits ignoring detection are on the platelet list.

This challenges the forecast that a red-cell ranking would clearly lead. Platelet detection frequency, red-cell spectra and Olink changes are different quantities. Intracellular proteins can be shared and missing measurements do not prove absence from a cell type.

## R15e/f | Competing explanations

**Post hoc, 11:38–42.** Selecting by the largest positive freeze–thaw coefficients gives 77 versus 49 opposite-direction pairs per hundred for Olink, 66 versus 42 for SomaScan on the original panels, and 79 versus 34 for SomaScan on the newer panels. The comparison set is always the hundred nearest zero. The coefficient from Candia represents a step in an ordinal variable for 3, 10 and 20 cycles.

A joint exploratory comparison of 1,335 original-panel targets conditions ranks on the other measured exposures, platelet and red-cell list membership, S5 membership, UK Biobank blood-cell, demographic, season, BMI and fasting variance terms, panel, dilution, detection and CV. Partial rank correlations with the gap were +.147 for Olink hemolysis, +.027 for SomaScan hemolysis, +.087 and +.056 respectively for freeze–thaw, +.048 for S5 membership and +.222 for the blood-cell term. Shared predictors and measurement error make the conditional estimates hard to interpret causally. A conditional correlation near zero can reflect overlapping information. See [the full set](partial.csv).

**Impact now.** R15a 6/10 for assay teams checking transfer across technologies. R15b 7/10 for collecting draw-to-spin time and analyzing it by case status. R15c/d 6/10 for including platelet measures. R15e/f 5/10 for resisting attribution to one handling step. High confidence in the matched summaries, low in any specific causal account. Potential 8/10 if prospectively balanced processing changes the fate of a replication candidate. Cross-check the actual processing logs, platelet counts, hemolysis indices and a balanced split of the same blood draws. A 24-hour stress test is an extreme contrast. Neither site is known to have used that delay.

[Sources, definitions and rerun](methods.md) · [Every group](groups.csv) · [All 48 joint targets](shortlist.csv) · [Selection counts](audit.csv).
