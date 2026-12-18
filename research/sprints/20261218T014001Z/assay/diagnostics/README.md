# Which measurements agree across laboratories, sample types and technologies?

AI-assisted preliminary analysis · 18 December 2026 UTC · [Detection audit](../context/) · [Original discovery data](../)

**The independent evidence leads to two different experiments.** For RGMA, check the original detection calculation and repeatability at the low end. For EDA2R, check exactly what each assay measures. Both assays in MESA had zero low EDA2R readings in the limit table, yet their transformed values correlated at only .247 in the comparison study. Replication on one instrument and interchangeability across instruments are different claims.

## R12a–c | Was a column moved?

**Forecast 11:08. Initial results 11:08–11:10. Extended at 11:14.** The [R10–11](../context/) discrepancy suggested a possible misalignment of the detection fractions. The evidence argues against a whole-column offset. Among 2,914 matched targets, NIH detection correlates .473 with UK Biobank (UKB) and .462 with UCL. For UCL and UKB the corresponding r is .898. Spearman correlations are .384, .403 and .836. A very different cohort, different plate rules or a change in specimen handling could affect the comparison.

Try all cyclic displacements of the **matched** targets in each of seven orders. Use target name, UKB table row, Olink ID, NIH workbook row, UCL workbook row, panel then dilution then name, and panel then dilution then ID. The correct displacement of zero wins all 14 comparisons of NIH to the others. No alternative gets above .272. This includes the preliminary ±80-position search. These permutations are diagnostics. They cannot exclude partial misalignment, a different definition of detection or an earlier mismatch before excluding some targets.

NIH detection correlates positively with NIH log₂ contrasts (rank .150) and negatively with UCL contrasts (−.208). The rank association of detection with the NIH minus UCL effect difference divided by the square root of summed squared SEs is .283 overall, .21 to .39 within panels, .32 where UKB detection exceeds 99.9%, and .05 where UKB detection is at most 50%. This is a descriptive standardization, without any reference distribution. Contrast estimates, t values and indicators are interdependent. No specific technical cause follows.

**Impact 5/10 for R12a–b, 4/10 for R12c.** High confidence in alignment comparisons, low in attribution. Check the source definition and the original quantities used in the comparison. Do not reorder a column on this evidence.

## R13a–b | Serum versus plasma

**Forecast 11:09–11:10. Failed median test 11:15. Additional comparison 11:18–11:20.** [Shraim et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12418474/) report 19 paired samples in pediatric immune disorders. In [S1 and S2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12418474.1/mmc1.xlsx), rows 3–21, every protein has median paired serum minus plasma difference zero within 2.1 × 10⁻¹⁶. Exactly one difference is zero within 10⁻⁸ on 1,454 proteins, two on the remaining nine. [Model_development.R lines 5–46](https://github.com/shraimrawan/Olink/blob/main/Model_development.R#L5-L46) reads normalized tables. An original location shift cannot be learned from these centered differences. The data still address whether relatively high values in one matrix accompany relatively high values in the other.

| Target | S1/S2 column, A = 1 | Pearson r | Smallest r deleting one pair | Spearman ρ | Difference SD |
|---|---:|---:|---:|---:|---:|
| RGMA | 1163 | .947 | .938 | .914 | .237 |
| ART3 | 93 | .907 | .862 | .856 | .236 |
| MSTN | 933 | .962 | .948 | .947 | .376 |
| EDA2R | 459 | .980 | .836 | .791 | .244 |
| HSPB6 | 664 | .865 | .836 | .851 | .302 |

All five appear in S7 among the 551 validated transformation factors. In total, 1,456 targets match R10 by exact name and 549 of those have a factor. Median Pearson r is .693 overall and .922 for those 549. This selection favors agreement. The difference SD uses the published normalized values. Correlation can be high over a broad range and fail over a narrow disease range.

An independent comparison in [Christensen et al., Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC9664820/#Tab3) gives geometric serum-to-plasma ratios on **Target 96 Immuno-Oncology**, a different product. Twelve people with advanced biliary tract cancer contributed pairs. Exclude six targets at or above 75% low in either matrix, as described in Methods. IL-1 alpha, explicitly flagged and 100% low in both, still has a numeric ratio. A first pass counted 87 such entries. The missingness rule leaves 86 before matching. Of these, 60 have exact single-target matches and 20 more match after expanding abbreviations in the script.

The log₂ ratios correlate positively with NIH minus UCL detection across targets (rank .326 exact, .414 expanded). On the 68 also exceeding 99.9% detection in UKB, the expanded association reaches .591. That challenges a prediction of little directional agreement. However, among the 12 matched examples with all UCL readings above threshold and ≤16 at NIH, six ratios exceed one and six fall below it. There are **no matches to the 26 complete splits**. These observations cannot assign the sample matrix to a site, separate matrix differences from processing or justify a single normalization factor.

**Impact 4/10.** High confidence in the paired summary, moderate in comparisons across different products. Request same-platform paired reference material with the original offsets and flags intact.

## R13c–d | A measurement from a second technology

**Forecast 11:10 and 11:14. First results 11:15. Full comparison 11:20.** [Nicholas et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12847899/) studied the same EDTA plasma specimens with Olink Explore 3072 and SomaScan 7k. Use [ST2 and ST16](https://pmc-oa-opendata.s3.amazonaws.com/PMC12847899.1/41467_2025_67814_MOESM3_ESM.xlsx). Methods describe 1,930 participants for the comparison and 1,889 in the unrelated genetics subset. The latter number is the denominator in ST16. The paper uses standardized, rank inverse-normal transformed values and Pearson correlations. The first column of correlations below uses SomaScan ANML-SMP normalization, the second uses the alternative in ST2 H. These are two analyses of the same people. No assay results for SBMA are in these tables.

| Target | Olink low / 1,889 | SomaScan low / 1,889 | Cross-platform r | Alternative | ST2 / ST16 rows |
|---|---:|---:|---:|---:|---|
| RGMA | 2 | 0 | .598 | .572 | 1998 / 2193 |
| ART3 | 1 | 0, 0 | .810, .806 | .817, .830 | 96, 2374 / 1671, 1670 |
| MSTN | 8 | 0, 1,032 | .608, .220 | .603, .272 | 225, 503 / 77, 78 |
| EDA2R | 0 | 0 | .247 | .246 | 1535 / 2433 |
| HSPB6 | 0 | 0 | .745 | .810 | 859 / 57 |

Of 2,149 Olink IDs with matched data in all four comparisons, the rank correlation of MESA detection with UKB is .815, with UCL .737 and with NIH .269. Ordinary correlations .728, .701 and .328 give the same ordering. The forecast of more agreement with UKB and UCL holds. Of the 26 targets with no NIH readings above the limit and all UCL readings above it, 21 have MESA data. Their median MESA fraction above was 99.89%. The studies used different limit procedures. Nicholas et al. describe an assay-specific threshold based on the median of negative controls plus three fixed standard deviations across plates.

**Forecasts that failed.** Both EDA2R and MSTN were expected to agree better across technologies than HSPB6. Neither did. The forecast of at least .50 for RGMA holds. Comparison across targets needs care. The article prioritizes the highest-correlation probe per UniProt for its primary analysis. Here we retain [all 35 available pairs for 31 of the 40](probes.csv), then take the median within Olink ID. Only 12 of the 31 reach .50. Nine have no match. An initial script had treated the first 40 rows of Fig4 as the panel. Its assertion failed. We used all unique protein names in Fig4 intersected with the matched universe, yielding 40.

**Correction to the initial interpretation at 11:20.** EDA2R agreement is modest, but calling it exceptionally poor across assays in general would be misleading. Of 1,703 single-pair matches to this study, 861 have lower r. Among 355 single-pair targets with zero values below either threshold, 119 have lower r. Among 173 also meeting UKB duplicate CV ≤5%, 51 have lower r. The latter two comparisons were chosen after seeing EDA2R. A small cross-platform correlation can reflect different molecular forms, probe recognition, assay noise, the available range, normalization or phenotype mixture. One platform is not a universal reference standard.

The same warning applies to comparisons within other candidates. MESA ST16 reports 1,734/1,889 Olink TTN readings below the limit and the ST2 comparison gives r = .253 (row 167). A plasma assay for TTN and a [urinary titin fragment](../../titin/) require independent validation.

**Impact 5/10 for R13c, 6/10 for R13d.** High confidence in the tables and low in any mechanistic explanation. Potential 7/10 if a targeted paired study changes which method should be used to replicate SBMA results. Measure both assays on common aliquots across the disease range. Verify the molecular targets, genotype effects, dilution range and repeatability with the same sampling schedule.

## R13e | An unexpected association with a handling experiment

**Forecast 11:10, result 11:20.** [Candia et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12053949/), Figure 1, Statistical Methods and [Supporting Data 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12053949.1/pr5c00069_si_011.xlsx), studied hemolysis and freeze–thaw effects in 15 adult donors. The 90 plasma observations involve repeat conditions. Match Olink IDs, using UKB as a dictionary for the SBMA assay names. Of 1,458 matches, 1,455 names also match exactly across the source tables. CERT, NTproBNP and WARS have naming differences. The Olink coefficients H and FTC measure induced hemolysis and one step on an ordinal exposure scale representing 3, 10 and 20 cycles, respectively.

The hemolysis coefficients correlate modestly with NIH minus UCL detection (r = .110, rank .273). Among 15 of 26 complete splits with such data, 11 have a positive estimated effect, four a negative one, median +.062. They give little support for a single large downward effect of hemolysis on that group.

**The stronger pattern concerns case–control contrasts.** Across the same 1,458 assays, experimental hemolysis correlates with the NIH minus UCL log₂ **effect difference** at r = .578, rank .516. The individual estimates are +.254 for NIH and −.517 for UCL. The freeze–thaw effects correlate with the same difference at rank .362, and the SD of normalized paired serum–plasma differences at .530 over its 1,456 matches. The effects on these assays can share a common dependence on cell origin and abundance. These are descriptive results after several correlated comparisons. They give no evidence of how much hemolysis occurred at either site.

**Impact 6/10**, high confidence in the pattern, low in the exposure explanation. Look for the differential pattern in markers chosen by the independent experiment alone and in sources measuring other compartments. Check the original collection and processing conditions. No clinical correction is estimated.

### Reproduce

The primary articles, tables and relevant code linked above were inspected. Use the original SBMA and UKB workbooks from [R10](../context/) and the linked S1–S7, Supporting Data 6, [Christensen XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC9664820.1/PMC9664820.1.xml) and Nicholas ST2/ST16 workbooks. Use Python 3.12, numpy 2.5.5, pandas 2.2.3, scipy 1.17.0, openpyxl 3.1.5, beautifulsoup4 and lxml. Keep the sibling context code in place. All exports are group statistics or assay-level comparisons.

    python -B offsets.py data.xlsx sun.xlsx
    python -B handling.py data.xlsx sun.xlsx pair.xlsx hem.xlsx PMC9664820.xml mesa.xlsx

[Offsets](shifts.csv) · [Within-panel results](relationships.csv) · [Paired checks](paired.csv) · [Cross-platform distributions](agreement.csv) · [All comparisons](comparisons.csv). N, U and K represent fractions detected in NIH, UCL and UKB. M is MESA. In the comparison table p_ denotes Pearson and s_ Spearman. No P values are implied. `diffd` is the NIH minus UCL contrast difference, `diffz` divides by the combined SE, and `difft` subtracts the two t statistics. For sensitivity, `npu` and `npk` subtract probit-transformed UCL or UKB detection fractions from NIH, using (count + 0.5)/(total + 1) in the two SBMA samples to avoid infinities. Empty correlations reflect constants or fewer than ten available assays.
