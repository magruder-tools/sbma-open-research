# A kidney-related protein pattern separates two SBMA creatinine results

**L09a–e · AI-assisted and preliminary · 18 December 2026 UTC** · [Methods, data and code](methods.md) · [Single-locus predecessor](../profiles/)

**Decision for the next blood study.** Measure filtration and muscle mass separately. A general-population genetic pattern for lower filtration resembles the pattern of creatinine correlations at UCL. It goes in the opposite direction at NIH on the full panel. Part of this split also appears with variants chosen for their links to **cystatin C specifically**. Replacing creatinine with a single cystatin measurement would leave an important ambiguity.

These are comparisons of **40 proteins**, each already selected by the SBMA discovery study. A point in the comparison is a protein, not a participant. No one in the SBMA analysis was assigned a genotype or a filtration rate. There is no evidence here of impaired filtration in affected men.

## L09a | The positive direction extends beyond UMOD

**12:41 prediction, 12:50 analysis specification, 12:53 first results.** [Stanzick et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8285412/) identified 424 genomic regions associated with creatinine-based estimated glomerular filtration rate (eGFR). We matched 423 exactly and removed the region containing UMOD, the original lead. For **200** remaining markers, cystatin-based eGFR and blood urea nitrogen both support the original association at nominal P<.05 in the expected directions. For **76**, neither does. Class membership and direction were fixed without the protein results.

We asked whether the allele tracking *lower* creatinine-based eGFR tracks *higher* protein signal. We used the stored signed coefficient divided by its standard error in the [Oxford UK Biobank summary data](https://www.stats.ox.ac.uk/publication-data/sge/ppg/quickdraws/). This score measures signal relative to noise. Its average has no concentration units and it is not a test statistic for a pooled effect.

| Outcome | Positive of 200 | Positive of 76 | Mean score, both supports | Mean score, neither | Difference and approximate 95% interval |
|---|---:|---:|---:|---:|---:|
| Serum creatinine | 200 | 76 | 8.20 | 6.92 | +1.28 (+.14, +2.43) |
| Serum urea | 200 | 43 | 5.13 | −.19 | +5.33 (+4.63, +6.03) |
| CST3 protein | 190 | 40 | 2.01 | .09 | +1.91 (+1.57, +2.25) |
| **EDA2R** | **183** | **50** | **1.57** | **.50** | **+1.07 (+.61, +1.53)** |
| ART3 | 166 | 54 | 1.39 | .71 | +.68 (+.19, +1.16) |
| RGMA | 153 | 56 | .97 | 1.12 | −.15 (−.73, +.43) |
| FABP3 | 169 | 45 | 1.27 | .44 | +.83 (+.40, +1.26) |
| CA3 | 117 | 44 | .29 | .50 | −.20 (−.70, +.29) |
| TTN | 111 | 49 | .18 | .54 | −.36 (−.65, −.07) |
| MSTN | 137 | 54 | .64 | 1.02 | −.38 (−.93, +.16) |

All three highlighted candidates point up together for 133 of the 200 markers. All point down for just one. In the [SBMA case–control comparisons](https://insight.jci.org/articles/view/176383), EDA2R rises while ART3 and RGMA fall at both sites. The common renal direction **cannot by itself reproduce that split**. This is a challenge to a single shared explanation. Contributions from several processes can coexist.

## L09b/d | Specificity is uneven

**12:53, further checks 12:54–13:00.** The forecast of stronger average effects for all three proteins failed for RGMA. The contrast is strongest for EDA2R. FABP3, a small muscle protein, also shows a clear difference. A response to this set of markers is neither unique to EDA2R nor proof of clearance. In particular, the circulating molecular forms and assay binding sites are uncertain.

* Match each of the 76 controls to one distinct dual-supported lead on the measured strength of its creatinine association. Mean creatinine scores are then 6.97 and 6.92. EDA2R still differs by +1.07 (+.59, +1.55), but ART3 by +.46 (−.19, +1.12) and RGMA by −.30 (−1.05, +.44). Among the 73 matches within .5 units, the EDA2R difference is +1.00 (+.57, +1.44).
* Restrict the original groups to strong CKDGen signals with support in a separate meta-analysis. For 115 versus 36 leads the three differences are +1.43, +.96 and −.03.
* Dropping each chromosome in turn leaves the EDA2R difference between +.97 and +1.15. Excluding the five largest absolute scores within the 200 leaves a mean of +1.49.

The intervals cluster by chromosome. They describe variation across these regions, given the selection and grouping. They omit the considerable uncertainty in the **SBMA** measurements and cannot account for all shared-sample bias. Clinical chemistry, the protein assays and some discovery or support tests reuse UK Biobank participants.

## L09c/e | Which site's correlation pattern resembles which genetic pattern?

**12:53, sensitivity results 13:00.** For each protein average its score over the markers in a group. Compare the ranking of those 40 averages with the ranking of the 40 **within-case** protein–creatinine correlations in the [Tebbenkamp workbook](../../traits/). The two UCL columns distinguish the reported r from the correlation implied by t in a [one-covariate linear model](../../partial/).

| Markers or restriction | Markers | Proteins | NIH | UCL | UCL from t | UCL minus NIH on reported r |
|---|---:|---:|---:|---:|---:|---:|
| Both supporting traits | 200 | 40 | −.308 | +.459 | +.410 | +.767 |
| Same, remove EDA2R, ART3 and RGMA | 200 | 37 | −.475 | +.413 | +.364 | +.888 |
| Same, >90% detected at both sites | 200 | 14 | +.033 | +.631 | +.530 | +.598 |
| Cystatin support only | 118 | 40 | −.127 | +.420 | +.358 | +.546 |
| Urea support only | 28 | 40 | +.266 | +.051 | −.018 | −.215 |
| Neither | 76 | 40 | +.176 | +.195 | +.117 | +.019 |
| Creatinine-specific comparison | 51 | 40 | +.199 | +.138 | +.120 | −.061 |
| Cystatin-specific comparison | 38 | 40 | −.226 | +.329 | +.371 | +.555 |

The dual-supported set favors UCL as predicted. The prediction that the **neither** set favors NIH fails. Its profile correlates .811 with the creatinine-specific one. The dual profile correlates .632 with the cystatin-specific one. [Titan et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13738152/) intended these last two groups to capture **nonfiltration** influences. Their design does not establish zero filtration effects. We could orient and match only 38 of their 48 cystatin-specific loci. Even this imperfect comparison raises an alternative to assigning the site gap to filtration.

For the dual profile, leaving out a chromosome gives gaps .723–.784, and leaving out one protein .696–.871. Repeating with sign fractions gives .846 and with medians .806. On 115 strong, externally supported eGFR leads the gap is .752, compared with −.001 on the corresponding 36 controls. Removing rank associations with blood-cell contributions, CK, the disease contrasts or detection frequency in turn leaves gaps .70–.85. **The negative NIH sign disappears on the small high-detection subset.** Changes in panel composition as well as assay limits are plausible. Post hoc adjustments across proteins cannot adjust individual patients.

## What would change this interpretation?

**Current impact 5/10 for study design.** High confidence in marker matching and the reproducible rank difference. Moderate confidence that the profile merits a dedicated control. Low confidence in any particular cause. The strongest objection is that a protein panel dominated by related muscle measurements, selected using both sites, can turn a few correlated biological or technical differences into a large difference between ranks. Counting 200 genetic regions cannot add independent SBMA participants. The failures for RGMA and the neither group matter.

**Potential 7/10** if within-visit measurements across several sites separate the effects. Obtain paired creatinine, cystatin C, serum urea, a direct filtration measurement in a subset, quantitative muscle mass, CK and duplicate protein measurements above reliable detection. Record age, inflammation, medications, fasting and processing. Repeat on the same men. Distinguish between-person from within-person changes. Include FABP3 and CA3 as contrasts, retain ART3 and RGMA as challenges to a common direction, and predefine which protein assay represents EDA2R. A persistent site difference after harmonization and direct filtration adjustment would weaken the renal explanation.

[Methods and replay](methods.md) · [Mean and sign results](loci.csv) · [Group differences](comparison.csv) · [Rank comparisons](ranks.csv) · [Controls](sensitivity.csv) · [Matching](strength.csv)
