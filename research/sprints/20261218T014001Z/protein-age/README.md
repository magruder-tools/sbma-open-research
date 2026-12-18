# Does age adjustment change the NIH protein screen?

AI-assisted exploratory reanalysis of Tebbenkamp et al. No independent biological replication. All times are UTC on 18 December 2026. These checks concern discovery **case–control** contrasts. They do not resolve within-SBMA associations with creatinine.

## P05 · The age term needs clarification, but all 40 pass a conditional stress test

**First result 01:47:15, bounds 01:47:55, numerical verification 01:52:41.** The NIH discovery sample had 15 men with SBMA and 15 controls. Figure 2 and Statistics describe an age-adjusted regression. A conventional regression with an intercept, group and one age slope on those 30 observations has 27 residual degrees of freedom.

- All 2,925 NIH protein t and two-sided P pairs instead match **28** degrees of freedom. The largest absolute P discrepancy is 2.7 × 10⁻¹⁵ or less. At 27 degrees of freedom the smallest discrepancy exceeds 2.4 × 10⁻¹⁰. Thirteen of 14 NIH conventional laboratory tests match 27, and GH matches 26.
- Every NIH protein log₂ contrast multiplied by 150,000 is within 5.3 × 10⁻¹⁰ of an integer. This would happen if each contrast were the difference of two 15-person means of values reported to four decimal places. None of the 14 labs or 2,923 UCL protein contrasts fits within 10⁻⁸. The number of decimals in individual measurements is a hypothesis. It was suggested by the repeating tails of the printed contrasts, then checked on the entire workbook.
- A conventional single-stage age-adjusted regression on all 30 specimens cannot explain these degrees of freedom. An analysis of previously adjusted, requantized data, an unusual reference distribution, a distinct model version or an analysis on other rows might. Age matching at recruitment alone would allow a two-group calculation. The paper describes technical normalization and controls, without specifying an age adjustment during plate processing. These findings cannot establish which pipeline produced the table.

**What this changes.** If the 2,925 rows indeed came from standard equal-variance two-group regressions, a common linear age slope with the rounded ages in Table 1 **cannot remove the sign or the Benjamini–Hochberg significance of any of the final 40 NIH proteins at 0.05**. This uses all 2,925 tests for adjustment. A separate sensitivity analysis includes the 14 laboratory P values unchanged. This is a deterministic bound on a specified reanalysis of the same sample. It provides no confidence interval for the effect in new participants.

| Protein | Workbook row | Conditional range of log₂ contrast | Upper bound on adjusted P |
|---|---:|---:|---:|
| EDA2R | 66 | +1.11869 to +1.30115 | 0.000427 |
| RGMA | 65 | −1.07381 to −0.92516 | 0.000355 |
| NDUFS6, largest upper bound | 391 | +1.09976 to +1.42944 | 0.048808 |

The conclusion applies to this narrowly defined age adjustment. It assumes the Table 1 ages apply to these exact groups, ordinary homoscedastic standard errors, all 30 measurements, an intercept and no other terms. It does not cover a nonlinear age effect, an age-by-group interaction, additional confounders, different normalizations, altered rows or clustering. The assay detection issue for RGMA remains. The sign of a case–control difference may say little about progression.

**Judgment.** Current impact 5/10. Analysts can keep the 40-protein screen as a discovery result while verifying precisely what was adjusted. High confidence in the arithmetic, moderate in the unadjusted interpretation. To settle the question, obtain the NIH model formula, input scale and residual degrees of freedom for rows 65 and 66 and the lab rows, including any earlier age adjustment. No participant records are needed.

### Derivation

Let d = 28, h = 1/(1/15 + 1/15) = 7.5, b be the observed group contrast, s its standard error and t = b/s. Under the assumed model the within-group sum of squares of protein is d h s². Write Δ for the difference in age means, W for the within-group sum of squares of age, and ρ for the correlation of age with protein after subtracting their separate group means. Define q = Δ √(d h / W). Subtracting the within-group age slope times Δ from b gives

    b_age = b − s ρ q
    t_age = (t − ρ q) √[(d−1) / ((d + q²)(1−ρ²))].

The age-adjusted residual sum of squares is multiplied by 1−ρ² and its degrees of freedom drop by one. Variance of the estimated group contrast also includes the factor 1 + q²/d for age imbalance. These identities presume a positive residual variance. The formulas hold in the limit approaching a perfect within-group correlation.

Table 1 gives 57.6 (SD 7.8) years and 58.7 (SD 7.3) years. Allow ±0.05 in each entry. Then |Δ| ≤ 1.2 and W ≥ 14(7.75² + 7.25²). Hence |q| ≤ Q = 0.437935, rounded up. The coefficient range is b ± sQ. For |t| > Q the smallest absolute t at fixed q occurs at ρ = q/t. Consequently an absolute t lower bound for every protein is

    √[max(0, t² − Q²) (d−1) / (d + Q²)].

Convert the bounds to two-sided P ceilings using 27 degrees of freedom. Apply Benjamini–Hochberg once to all 2,925 ceilings. This remains conservative because each adjusted P is monotone in every raw P, even if ranks change. For example, its expression as the minimum of m × max(P in S) / |S| over sets S containing that test is monotone. Cap at one. A direct fit using artificial centered vectors verifies both the formula and attaining the extreme for each selected protein. The script compares two implementations of the adjustment.

## P07 · The stricter fold threshold retains fewer hits than the Results wording suggests

**First result 01:47:55, denominator check 01:48:55.** The published discovery counts reproduce exactly with adjustment across proteins within each site, adjusted P < 0.05 and AboveLOD > 50%. Recomputing protein-only Benjamini–Hochberg gives maximum absolute discrepancies below 5.1 × 10⁻¹⁶. The forecast that conventional labs entered the 185 count was refuted. Adding |log₂ fold change| > 0.5 gives the following counts.

| Denominator | NIH | UCL |
|---|---:|---:|
| All site-specific hits | 144/185 (77.84%) | 258/280 (92.14%) |
| 46 hits shared by both sites | 44/46 | 44/46 |
| 40 shared and directionally concordant | 39/40 (97.5%) | 38/40 (95%) |

The paper gives 95% for NIH and 97.5% for UCL. Those percentages match the last row in the opposite order. That suggests a possible explanation, without establishing how the figures were calculated. NGRN is below the cutoff at both sites, THOP1 only at UCL. The supporting workbook rows are 93 and 212 for NGRN, 251 and 316 for THOP1. Dropping the detection filter yields 51 shared hits. Including exactly 50% yields 47. The source's strict filter gives 46, of which 40 have the same sign and 38 meet the added cutoff in both sites. Neither EDA2R nor RGMA drops out.

**Judgment.** Current impact 3/10. High confidence in the counts. Specify the population of hits before using a percentage to justify panel reduction. The remaining question is which denominator, site order or effect-size rule the authors intended.

## P08 · CK and ACTN2 switch order in the adjusted column

**First result 01:49:56, sensitivity check 01:50:22.** The paper's count of 20 of 40 selected proteins with smaller P than creatine kinase (CK) at NIH reproduces using raw P or applying BH to all 2,939 deposited NIH P values together. Direct comparison of the stored adjusted values gives 21. CK, row 44, has P = 3.18650 × 10⁻⁷ and adjusted P = 4.45958 × 10⁻⁵. ACTN2, row 45, has P = 3.34413 × 10⁻⁷ and adjusted P = 4.44618 × 10⁻⁵. The smaller raw P has the larger adjusted P. A single ordinary BH adjustment of that raw vector cannot do this.

The 14 lab values do not reproduce under lab-only BH, joint BH, or adding each lab separately to the 2,925 proteins. For six significant labs, 2939 × P / adjusted P gives integers 14, 21, 54, 97, 157 and 215. Their raw ranks among all NIH rows are 16, 23, 52, 100, 161 and 207. A different vector of protein P values in a 2,939-test run could explain this. Such an analysis is compatible with the P05 upper bounds and remains unverified. BH can also assign a value from a later rank, so the ratio does not generally identify the raw rank.

At least 16 selected NIH protein P values stay below the stored raw CK P under the P05 age sensitivity assumptions, keeping CK fixed. Smaller P alone does not measure clinical usefulness or longitudinal sensitivity. **Current impact 3/10.** High confidence in the ordering and low confidence about its cause. Use a single documented model and multiplicity family for the comparison.

## P09 · Correction to an apparent discrepancy in the cross-site correlation

**01:49:03 initial check, 01:51:25 correction.** Comparing the 46 log₂ contrasts gives Pearson r = 0.8763, apparently different from 0.78 in Results. Direct inspection of Figure 2E on PDF page 4 shows that the plotted axes are **t statistics**. Those values reproduce r = 0.776536 and the nominal P = 2.26334 × 10⁻¹⁰. The apparent discrepancy disappears. The 46 tests are preselected and biologically dependent. The nominal P is reproduced only as an internal arithmetic check. **Current impact 2/10.** High confidence. Specify the scale when citing cross-site concordance.

## Source and replay

- [Tebbenkamp et al., JCI Insight, 2024](https://insight.jci.org/articles/view/176383) and [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11383357.1/PMC11383357.1.pdf). Inspected Results page 2, Table 1 page 3, Figure 2 caption and panel E page 4, proximity extension assay and Statistics page 12, Data availability page 13. The publisher version history inspected on 18 December 2026 displayed one version, 8 July 2024.
- [Supplemental PDF](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf), Supplemental Table 1. [Supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) inspected directly. The sheet named `Fig2 B.D+Fig3` has headers in row 2, 5,862 rows of estimates in A3:H5864, and only NIH and UCL labels. A and B are protein and site, C is log₂ contrast, D standard error, E t, F raw P, G adjusted P and H percentage above detection. These are the same discovery groups used in the earlier BP-10 work. No participant-level measurements, source regression code, separate Nido contrasts or plate report were used.
- [Model comparison](results/case_control_models.csv), [age bounds](results/age_bounds.csv), [selection counts](results/selection_counts.csv), [CK comparison](results/ck_comparison.csv), [lab checks](results/lab_checks.csv), [Figure 2E](results/fig2e.csv). Results are exploratory and selected after seeing previous work. The age hypothesis arose after viewing repeating decimals. Additional cutoffs and the alternative CK comparisons were sensitivity checks.

Download the unmodified supporting workbook outside this folder. With Python 3.12, numpy 2.3.5, scipy 1.17.0, pandas 2.2.3 and openpyxl 3.1.5, run

    python analyze.py /path/to/jci.insight.176383.sdval.xlsx /path/to/new-results

The script checks SHA-256 before reading, writes aggregate CSVs and verifies the key results. The two-sided t/P match count uses relative error below 10⁻¹⁰. Clinical lab names are listed in the code. The two remaining NIH-only proteins are ARHGAP25 and SMAD1.
