# Do the two reproductive markers also fall in men with ALS?

**L13c/e/g · 18 December 2026 UTC · AI-assisted and preliminary** · [SBMA finding](../) · [Source and analysis details](methods.md)

**No large parallel decline is evident.** A separate ALS study makes the SBMA observation more interesting and also shows why an unbalanced assay comparison could be misleading. All results here reuse a single study by [Chia et al.](https://doi.org/10.1038/s41591-025-03890-6). They cannot establish a difference between diagnoses. In particular, neither disease cohort can serve as the other's control.

## L13c | Compare men with men

At 13:47 I predicted smaller decreases or none in male ALS. At 13:48, the authors' mixed-sex estimates were positive for all three markers in both splits. Before examining the deidentified assay data, I predicted that the male results would largely hold against either comparator group. First results at 13:53, followed by plate and matching checks through 14:15.

| Change in men with ALS minus controls, NPX | Training 96/172 | Testing 25/43 | Combined 121/215, with 95% CI | Matched 84 pairs, with 95% CI |
|---|---:|---:|---:|---:|
| SPINT3 | +.321 | +.562 | +.363 (.036 to .690) | +.336 (−.094 to .767) |
| EDDM3B | +.042 | +.061 | +.048 (−.128 to .225) | +.084 (−.118 to .285) |
| INSL3 | +.285 | +.372 | +.306 (.034 to .579) | +.410 (.061 to .760) |

[Adjusted results](adjusted.csv) use age and assay plate, plus split in combined models. [Matched comparisons](matched.csv) require the same plate and at most five years between ages, without reusing anyone. The mean absolute age gap is 1.23 years. With different tie breaking, means range from .240 to .410 for SPINT3 and .004 to .122 for EDDM3B. These are sensitivities on the same observations. Intervals are pointwise and do not correct for the many tests.

* Against healthy controls alone, adjusted estimates are +.425, +.108 and +.349. All neurological controls used EDTA. Restricting to this tube leaves 18 male cases and 99 such controls. The estimates are +.518, **−.006** and +.105. The 16 matched pairs in that subset give +.753, +.203 and −.051, all with wide intervals. A separate small NIH subset (12 versus 17 males) gives −.148, +.171 and +.204 with age and tube adjustment.
* The equal-weight average of SPINT3 and EDDM3B minus INSL3 gives **−.101** (−.362 to .160) in the pooled regression, −.201 (−.521 to .120) in matched pairs. By contrast the two SBMA group summaries give −2.65 at NIH and −1.14 at UCL with substantial uncertainty. A quieter version of that split could exist in ALS. EDDM3B alone relative to INSL3 has nominal P=.046 in the pooled model. There is no correction here for selecting this comparison.
* Only one of 336 men has an EDDM3B reading at or below the reported limit. None does for SPINT3 and five do for INSL3. Replacing such values by the limit gives +.363, +.049 and +.288. The [sex interaction checks](sex.csv) give nominal P>.28 for all three under common age and plate slopes. Interpretation in women is limited by lower detection, particularly for INSL3.
* For comparison, ART3, MSTN, RGMA and EDA2R effects in the same 336 men are −.473, −.281, −.255 and +.967. These follow the SBMA directions, as in the [original comparison](../../../als_effects/). The post hoc checks on ACRV1 and TEX101 give −.342 and −.196, opposite their positive SBMA point estimates. TEX101 has assay warnings on one plate.

## L13e | A reference shift nearly as large as the proposed biology

**13:54 clue, 13:58–14:05 predictions, 14:11 results.** Unadjusted male case differences are +2.227, +.757 and +2.198 NPX for SPINT3, EDDM3B and INSL3. Age and split alone barely change them. Of 121 cases, 103 used heparin. Of 215 controls, 74 did. Plate and tube are inseparable here.

To see how big this problem could be without any ALS cases, use only the 214 healthy controls of both sexes. These are adjusted differences between collections using heparin and EDTA. Two normalization procedures use different reference plates.

| Target | NPX gap | Detection limit gap | Difference of gaps | Absolute NPX gap rank / 2,886 |
|---|---:|---:|---:|---:|
| SPINT3 | +3.806 | +4.035 | −.230 | 2 |
| INSL3 | +3.667 | +3.947 | −.280 | 4 |
| KLK3 | +2.124 | +2.180 | −.056 | 13 |
| EDDM3B | +1.565 | +1.522 | +.043 | 22 |

[All focal offsets](offsets.csv) · [Reference groups](reference.csv)

The apparent shifts also occur separately in men and women. Some of the difference looks like a change in the reference scale. Subtracting the limit from NPX as a **diagnostic check only** puts SPINT3, INSL3 and EDDM3B at ranks 2,008, 1,818 and 2,711. The ten strongest positive male associations have a median absolute gap of .790, dropping to .193 in that check. It fails broadly. The median across all assays **worsens** from .183 to .405. Tube chemistry, country, collection, plate, lot and intensity normalization can travel together. It is impossible to attribute the offsets to any one of them, or to infer the same artifact in SBMA.

The unstratified fractions of case–control comparisons in which the case has higher SPINT3, EDDM3B and INSL3 are .776, .725 and .780. Restricting to 2,204 [same-plate comparisons](plate.csv) gives .597, .525 and .579. Each subject can contribute many comparisons. Neither result is a validated diagnostic performance estimate.

## L13g | Shared movement is also vulnerable

**14:09.** In 116 healthy male controls, INSL3 has rank correlations of .794 with SPINT3 and .808 with EDDM3B. Projecting the ranks off age rank, split and plate reduces these to .401 and .538. Among men with ALS the comparable partial correlations are .137 and .280. Among neurological controls they are .068 and .073. The two index markers remain positively correlated with each other in all three groups. [Correlations](correlations.csv) are cross-sectional, unlike changes in the [Australian intervention](../../hormones/archive/). Restricted ranges and technical covariance can matter in both settings.

**Impact today.** L13c/e 5/10 for cross-disease design, L13g 3/10 for the co-movement hypothesis. High confidence in the within-file contrasts, moderate that the markers behave differently across studies, low for disease specificity. Potential 7/10 if a direct, independently processed comparison shows selective divergence. The next check needs the same collection method and interleaved case and control samples, with reproductive and medication controls. A difference by storage or calibration alone would change the interpretation.
