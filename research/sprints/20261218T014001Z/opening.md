# First checks and forecasts

AI-assisted preliminary research. Times on 18 December 2026 UTC. Scores concern an immediate research decision out of 10. Potential scores depend on the stated test. This is a rolling record. Some forecasts were logged locally before outcomes and copied here afterwards. None is a formal preregistration.

## G01 · 01:47 · The overlap trap

[Prior analysis](../../genetic-evidence/) compared UK Biobank exome and genome counts at AR. In [Pounraja et al.](https://doi.org/10.1038/s41586-026-10345-6), [supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM3_ESM.zip) S11 B5:D5 show 452,693 exomes, 465,021 genomes and 448,109 both. S12 UKB counts in four disjoint reported ancestry categories sum to 5,836 exome calls at ≥38. Tempting subtraction would force at least 5,836 − (452,693 − 448,109) − 290 = 962 disagreements. **Withhold that conclusion.** S1 H4 retains just 451,576 genomes and S11 uses a larger count. Without evidence that “both” passed both filters, omitted samples could absorb this whole bound. The explicit threshold cross-tab among those passing both filters remains essential. Confidence high in the denominator warning, impact 4/10.

## G02 · 01:49 · Post hoc question before calculation

S2 F4:H7 shows zero female double expansions at ≥38 in the exomes despite a large marginal total and a substantial male frequency. Test an allele-pairing null conditional on the count of qualifying chromosomes in females. Predict a strong deficit for the exome calls, unlike genomes. The chief threat is definition. A heterozygous label might cover haploid male calls, or a pipeline might structurally suppress female double calls. Examine sex-specific exclusion, single versus double thresholds, founder structure and technical alternatives. Current impact 2/10, low confidence in mechanism, potential 6/10 if this provides a diagnostic for platform quality.

## L01 · 01:44 · Is there an inherited alternative for a blood marker?

AR and EDA2R are neighbors on the X chromosome. A nearby variant affecting protein measurement might travel with an expansion background in a founder sample. Prediction before checking association data: a local genetic association with measured circulating EDA2R on a comparable platform. Test magnitude against the two observed [case–control contrasts](https://insight.jci.org/articles/view/176383), look for independent backgrounds, and check whether X was even tested. No relevant association in a powered X analysis, too small an effect, or convergence in genetically matched samples would argue against this explanation. Impact 2/10, low confidence. Potential 7/10 only if an assay or inherited effect materially alters interpretation.

## P01–P04 · 01:43–01:46 · What UCL correlations describe

The [Fig4 workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) is the same material as [BP-10](../../biomarker-cross-checks/). Earlier sign differences motivated this audit. P01 predicted variable implied test degrees of freedom by UCL protein. Instead they appear constant within a trait. At EDA2R–creatinine (row 67), t and P fit 14 while r and t imply about 12 under a simple Pearson model. Do not infer a sample size from r alone.

P02 predicted excess matrix rank. Two calculations find the 19th and 20th singular values of the 40 × 20 matrix are 0.02186 and 0.02051. The rank limit for centered Pearson coefficients on one common visit for 19 people is 18. P03 predicted at least 12 of 22 selected walking and stairs baseline correlations differ from Fig4. All 22 appear different in [Supplemental Fig. 5](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf). P04 predicted that swapping lab order would change the tests. That failed in all 10 reversed pairs. Missing values, repeat visits or different estimators could all be legitimate. Check analysis rows and definitions before attributing any sign change to biology or miscoding. Initial impact 4/10, moderate confidence pending full replay.

## P05–P07 · 01:46–01:49 · Regression and filtering

P05. The paper states adjustment for age. In the same workbook, Fig2 B.D+Fig3, 2,925 NIH estimates lie on the grid expected for differences between two means of 15 observations recorded to four decimals. Their t and P fit 28 residual degrees of freedom, versus 27 expected from a usual full-rank model including age. Preprocessing and alternative methods remain possible. Test the largest age effect permitted by published margins before drawing substantive conclusions. P06. Check denominators in detection and ROC summaries against visits as well as people. P07. The apparent fraction of hits retained by the stated fold-change threshold depends on which subset is counted. The 40 concordant hits yield 39/40 NIH and 38/40 UCL, in the reverse site order of the Results percentages. Test the full denominators too. Provisional impact 4/10 for P05 and P07, 2/10 for P06. Moderate confidence in the numerical fingerprints, low in their cause.

## T01–T04 · 01:44–01:49 · Trial measurements

- T01. [PIONEER protocol](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf) v11, §6.2.12 and Table 1 do not establish the two-minute distance as part of the six-minute test. Check for repeat-test gains comparable to half a year of decline. Impact 2/10.
- T02. [Registry](https://clinicaltrials.gov/study/NCT06411912?tab=results) outcomes 8–11. The forecast of poorer coverage held, but peak cadence did not lead the four measures by absolute standardized placebo change. Only 27 of 54 had a reported baseline and 23 had changes versus 52 for clinic six-minute walking. Compare valid-day rules and report both stability and yield. Impact 5/10 for wearable design, high confidence in counts, low in cause.
- T03. Check the 0–30 range in outcome 4 against the [six items](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/) scored 0–4 in the two stated domains. Verify change direction separately. Impact 4/10 for coding, no efficacy inference.
- T04. An [earlier comparison](https://doi.org/10.1007/s00415-011-6251-2) motivates a prediction of at most 0.5 points of annual ALSFRS-R decline on another placebo arm, with less attenuation for walking. Check reuse of participants. Impact 3/10 and low confidence.

## M01–M02 · 01:45 · Mouse muscle tests

[Prospective details](muscle-forecasts.md). Test whether a fetal-to-adult acetylcholine receptor transcript ratio falls after AR lowering and whether muscle AR deletion and denervation signatures separate. A transcript ratio may change through either component. Context includes prior model differences ([2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6470984/), [2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9258097/)). Current impact 2/10 each, low confidence. Potential 6/10 if orthogonal models support a decision about which readout to use. No human response prediction.
