# P57c–d · Which ALS stage has the higher ALDH3A1 level?

AI-assisted, preliminary · 18 December 2026 UTC · [Plasma comparisons](README.md)

**Use the plotted group labels and verify the fitted contrast.** [Su et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13683052/) measured UK Biobank samples taken before diagnosis or from people already diagnosed with ALS. Their main prospective risk analysis and the small cross-sectional stage comparison ask different questions. In [Table S3, row 117](https://pmc-oa-opendata.s3.amazonaws.com/PMC13683052.1/JCSM-17-e70405-s003.xlsx), ALDH3A1 has HR 1.014 (95% interval .866–1.187, P=.861, 281 events in 50,942). The row's nominal proportional hazards test P=.000875 warrants checking time dependence, with many tests performed. Table S19 places ALDH3A1 first among the five proteins passing the authors' adjusted threshold for a stage difference.

## P57c · An apparent sign conflict

**Forecast 15:16, first result 15:17, check 15:24.** The column label in S19 says symptomatic ALS versus prediagnostic ALS. All five coefficients are negative. All five **plotted medians are higher for Baseline ALS** than Converted ALS in [Figure S18 a–e](https://pmc-oa-opendata.s3.amazonaws.com/PMC13683052.1/JCSM-17-e70405-s001.docx). Baseline ALS means symptomatic at enrollment. Converted ALS means people sampled before later diagnosis. [Methods supplement, ANCOVA paragraph](https://pmc-oa-opendata.s3.amazonaws.com/PMC13683052.1/JCSM-17-e70405-s002.docx) describes 45 and 291 people before assay-specific missingness.

| Assay | Group sizes | Reported effect | Approximate plotted mean, converted minus baseline | Plotted variance ratio, baseline / converted |
|---|---:|---:|---:|---:|
| ALDH3A1 | 43 / 281 | −.869 | −.780 | 4.38 |
| GALNT5 | 41 / 265 | −.244 | −.223 | 1.94 |
| RBFOX3 | 43 / 268 | −.363 | −.539 | 2.72 |
| CHCHD6 | 42 / 266 | −.252 | −.232 | 4.32 |
| CORO6 | 40 / 260 | −.368 | −.391 | 4.32 |

The last two columns are estimates from smoothed distributions. The agreement is consistent with prediagnostic minus symptomatic coding. In an external direction check, all five have positive plasma contrasts for cases versus controls in both Chia splits. Across 2,850 uniquely matched assays the S19 rank correlations with Chia are −.208 and −.175. For the 33 in Chia Table 1, 30 signs oppose S19 in each split. One important exception is NEFL, with S19 estimate +.055 and no significant stage difference (Fig. S19a). The two comparisons use different populations, references and covariates. Correlated assays cannot be counted as independent tests. Group medians can also disagree with covariate-adjusted means. The reference level and one fitted mean per group would resolve the coding. No within-person trajectory can be inferred.

## P57d · Why the reported uncertainty deserves checking

**Forecast 15:17 after seeing the figures, quantitative checks 15:20–26.** Every t statistic, two-sided P and Benjamini–Hochberg (BH) adjustment across 2,920 rows reproduces with inferred t degrees of freedom. The group totals exceed apparent residual degrees of freedom by 24–32. This may combine missing covariates and model parameters. The five inferred degrees of freedom are 294, 275, 279, 276 and 268. Fig. S18e appears to print FDR .038 for CORO6. Table S19 gives .03085, which reproduces from the raw P values. Both are below .05.

The group with 40–43 observations has more variable plotted measurements. When the smaller group also has greater residual variance, a common variance can give too much precision. Consider two groups of sizes n and m with variance ratio r. The ratio of unequal-variance to equal-variance standard errors in a simple mean comparison is

    sqrt[(r/n + 1/m) / { ((n−1)r + m−1)/(n+m−2) × (1/n + 1/m) }].

**Sensitivity exercise only.** Multiply just the five reported SEs by this factor. Hold coefficients, degrees of freedom and the other 2,915 P values fixed and recompute BH. With r=1.25 only ALDH3A1 survives. With r=1.5 none survives. Using the estimated ratios in the table yields SE multipliers 1.27–1.65 and adjusted P values .226–.372. Selectively stressing the reported hits cannot provide replacement P values. The fitted covariate design, sample exclusions, residual variances and SE estimator are unknown. The displayed distributions include smoothing and covariate variation. Ordinary regression errors could be appropriate after adjustment. A model with robust errors could already have been used.

A check on **a different plasma dataset** gives a reason to take the concern seriously. In Chia the age, sex and plate model for EDTA samples, with 38 ALS cases and 251 controls, has ALDH3A1 SE .187 by ordinary regression and .351 with HC3. The association remains large. The five pooled residual variance ratios in table order are 5.87, .83, 2.38, 1.28 and 2.37. The pattern is assay-specific and need not match the UK study.

**Judgment.** P57c and d each 5/10. High confidence on the raw table check, moderate on contrast direction, low on actual adjusted residual variance. Verify the contrast and request a common complete-case sensitivity fit with HC3 or robust bootstrap for the entire family before choosing stage markers. This matters for SBMA investigators choosing symptomatic comparison groups and evaluating whether time since onset could explain a blood signature.

## Rerun

Use the [P52 dependencies and Chia merged data](../als_validation/methods.md) plus Pillow. Download Su's workbook and first DOCX linked above and Chia’s [discovery](https://zenodo.org/records/18894683/files/Differential_abundance_protein_analysis_DISCOVERY_ALS_vs_Healthy-and-Neuro-Controls_results.txt) and [replication](https://zenodo.org/records/18894683/files/Differential_abundance_protein_analysis_REPLICATION_ALS_vs_Healthy-and-Neuro-Controls_results.txt) tables, under the authors' [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/). We used new calculations on the data. Keep source files outside the repository.

```sh
mkdir -p checks ald
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B stages.py JCSM-17-e70405-s003.xlsx JCSM-17-e70405-s001.docx discovery.txt replication.txt checks
python -B plasma.py chia.tsv ald
```

- [stages.py](stages.py) checks SHA-256 digests, strips whitespace, removes repeated names in each table for cross-study comparisons, and keeps all S19 rows when recalculating significance. For each density curve, sum row spans between the two outer colored edges, including the central white box. Weight NPX coordinates by those widths to estimate moments. The primary threshold is 15% of the green or orange channel contrast. Use thresholds 3, 15, 40, 70 and 90%, each with the full width, doubled left, doubled right, one extra pixel at occupied rows, or a half pixel at empty rows as well. The smallest ALDH3A1 variance ratio among the 25 versions is 3.21. No correction for kernel bandwidth or truncation is assumed. The original figure is excluded.
- [plasma.py](plasma.py) reads the public Chia file through the validated [matrix reader](../locus/tract/als/bridge.py). Use complete records, OLS, ordinary and HC3 covariance, ratios of sample variances of residuals and single-observation deletion formulas. Correlations residualize each variable on age, sex and plate in each subset, optionally after ranking. Compare with a list of tissue markers and report the ten largest absolute correlations per specification. Nine requested labels lack a unique match. For AUCs use equal covariates and L2 logistic regression with C=1 as in [P55](../als_validation/overlap/bound.md). Use the authors' Testing designation with 74 controls in the revised raw file. The published differential table includes 75. The stage audit does not merge individuals across studies.
