# A UK Biobank measure separates the 46 selected SBMA hits

AI-assisted, preliminary · 18 December 2026 UTC · [Original assay comparison](../) · [Handling hypotheses](../handling/) · [Alternate measurements](../blood/)

**Ask for the blood counts and handling records before interpreting the discordant proteins.** Among the six proteins with significant differences in opposite directions in two SBMA screens, the lowest contribution of blood-cell measures to protein variation in UK Biobank was 10.13%. Among all 40 hits with differences in the same direction, the highest was 7.96%. The complete separation holds when dropping the detection requirement, but the gap narrows. It disappears when looking beyond joint hits.

![The six opposite-direction hits have higher blood-cell contributions than the 40 concordant hits. Single-screen comparisons overlap.](separation.svg)

## R16a | A pattern across thousands of assays

**Forecast 11:40, result 11:42.** The [R14 finding](../handling/) prompted a search for a measure of ordinary variation in the population. The UKB term is the increment in variance explained when blood measurements are added to the demographic model. It has no sign indicating whether a higher platelet count raises a particular protein.

For 2,897 clean assay matches in the [R15 analysis](../blood/methods.md), Spearman correlations with the NIH minus UCL gap were +.518 for blood measures, −.138 for the demographic base, +.101 for season, +.052 for BMI and −.122 for fasting time. The gap subtracts the UCL SBMA case-minus-control log₂ contrast from the NIH one. The blood-measure correlation is +.238 at NIH and −.488 at UCL. The UKB contribution has rank correlation +.491 with the gap in the original panels and +.556 in the newer panels. ST25 lacks separate center and genetic terms, so that part of the forecast remains open.

Among the 100 largest blood-measure contributions, 83 show higher NIH case levels and lower UCL case levels, compared with 22 among the nearest-zero hundred. On the newer panels alone it is 89 versus 23. Accounting for Olink hemolysis response, panel and dilution reduces the original-panel correlation from .491 to .274. Further assay-level controls leave .222 on 1,335 matches. The corresponding fully adjusted association on the newer panels is .403 among 1,152, where the Olink exposure coefficients are unavailable. These are different covariate sets.

## R16b | The apparent split is real in this table and highly selected

At 11:42 we saw all six and several concordant markers. Before looking at the remainder, we expected fewer than five concordant markers above .10. At 11:43 **none** exceeded it. A second implementation read the worksheet XML directly and used exact names in ST25, bypassing the first accession crosswalk. It confirmed all 240 comparisons by 11:45. Here are the extreme concordant marker and all six opposite-direction markers. NIH and UCL give source rows.

| Protein | NIH | UCL | UKB ST25 row | Added contribution | Direction in cases |
|---|---:|---:|---:|---:|---|
| THOP1 | 251 | 316 | 148 | 7.96% | Higher at both sites |
| SSNA1 | 135 | 401 | 2759 | 10.13% | Higher NIH, lower UCL |
| HGS | 436 | 384 | 1010 | 10.69% | Higher NIH, lower UCL |
| OTUD7B | 255 | 542 | 2371 | 12.49% | Higher NIH, lower UCL |
| UFD1 | 337 | 475 | 2792 | 12.65% | Higher NIH, lower UCL |
| NUDT5 | 324 | 342 | 950 | 13.25% | Higher NIH, lower UCL |
| HHEX | 399 | 318 | 2414 | 13.59% | Higher NIH, lower UCL |

The 240 comparisons share 46 assays. The sites have 15 cases and 15 controls at NIH and 19 cases and 12 controls with repeat records at UCL. A single influential draw, a processing difference or a shared cell population could shift many proteins together. **The threshold was chosen after seeing the data.** It has no diagnostic or externally validated interpretation. Selecting on adjusted P below .05 at both sites and detection above 50% at both can sort markers by their biological function, concentration, precision and susceptibility to a case–control sampling difference.

- Dropping detection includes three more concordant and two more discordant targets. The minimum discordant contribution falls to 8.65% (NARS1), still above THOP1. All 344 cross-group comparisons agree. The .10 cutoff now misses one.
- Among the detection-qualified targets passing adjusted P only at NIH, 18/22 above .10 show opposite signs versus 37/111 at or below .10. Among UCL-only hits the fractions are 109/123 versus 68/86. All 177 UCL-only opposite signs are higher at NIH and lower at UCL. Many estimates on the other side of each comparison are weak.
- EDA2R, RGMA, ART3, MSTN and TTN have added contributions of 1.95%, 1.79%, 1.30%, .65% and .34%. EDA2R has an unusually large base demographic contribution (40.01%, 14th among these 2,897). A broad concern about the screen is an inadequate explanation for every specific marker.

## R16c | What was added

[Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/), Methods under Effects of blood cell counts, and [Supplementary Information](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM1_ESM.pdf), printed p. 33 and Figure S14. The demographic model includes age, sex, their interaction, quadratic terms, ancestry and 20 genetic principal components. Additional terms include monocyte, basophil, lymphocyte, neutrophil, eosinophil, total leukocyte and platelet counts, hematocrit and hemoglobin. ST25 has 2,940 assays. Its D column agrees with C minus B within 1.01 × 10⁻⁷. A strict <10⁻⁷ check first failed at rounding precision. There are 39 negative blood-measure increments. We used the published values, leaving the type of adjustment or change in eligible observations unresolved. We do not take a square root or interpret the increment as a structural fraction due to one cell type.

## R16d | Check the adjustment before counting hits

**11:45–46.** We applied Benjamini–Hochberg adjustment to the reported raw P values. A first pass using all 2,939 NIH rows changed eight adjusted calls. Removing the 14 clinical tests reproduced every one of the 2,925 NIH protein adjustments to within 10⁻¹³. The 2,923 UCL entries likewise reproduce. The prediction that the clinical adjustments came from the combined vector failed. This independently repeats part of the earlier [P08 audit](../../protein-age/). The smaller raw P counts versus CK are 20 among the 40 selected markers, 21 among all 2,925 proteins.

Replacing all NIH adjustments with those from the combined vector is a sensitivity calculation only. It adds ABL1, BAG3 and SUSD4 to the joint set before detection filtering and two after. All 405 and 287 cross-group comparisons, respectively, still agree. These checks preserve the original interpretation of the protein-only adjustment.

## How it changes the next study

**R16a/b 7/10, R16c/d 4/10.** High confidence in reconstruction and selected ordering. Low confidence about actual counts, processing and any individual protein's response. Potential 8/10 if a prespecified site-by-case interaction is attenuated using objective counts or handling measurements in an independent study. A replication laboratory can audit sample type, time to processing, tube, storage, hemolysis index, platelet and leukocyte counts, allocation to plates and repeated draws within site. Measure count and ex vivo release separately. A biological effect on blood cells could itself be downstream of disease and disappear under indiscriminate adjustment. A comparison under balanced handling can distinguish that possibility from collection bias. Neither correction factors nor exclusions are proposed here.

### Reproduce

Inspected [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383) Table 1, Figure 2, [data.xlsx](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) `Fig2 B.D+Fig3` A3:H5864, and Sun [sun.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx) ST25 A4:J2943. For [rank estimates](../blood/partial.csv), [extremes](../blood/extremes.csv) and [candidate rows](../blood/sources_of_variation.csv), follow [the R15 instructions](../blood/methods.md). For the alternate 2,914-name crosswalk use Python 3.12 with the sibling [XML reader](../context/xmlcheck.py). This alternate universe does not impose unique simple UniProt identifiers. Both recover the same selected hits.

    python -B independent.py data.xlsx sun.xlsx
    python -B families.py data.xlsx sun.xlsx
    python -B strip.py data.xlsx sun.xlsx

[All diagnostic strata and panel exclusions](xml.csv) · [Adjustment families](families.csv). In xml.csv “both” in the group column means both adjusted P values pass. The numerical column “both” counts NIH-positive and UCL-negative estimates. The full crosswalk is used for the graphic. 
