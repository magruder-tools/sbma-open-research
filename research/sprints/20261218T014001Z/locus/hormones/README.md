# What could a fall in ART3 mean during treatment?

**L12a/b/e/f/g · AI-assisted preliminary analysis · 18 December 2026 UTC** · [Source checks and rerun](methods.md) · [Earlier assay audit](../measured/)

**An SBMA trial that changes sex hormone signaling needs to separate response to the regimen from change in disease.** Two proteins lower in both SBMA discovery samples also decrease following some hormone regimens in a separate population. This signal does not generalize to the full SBMA pattern. The result is a reason to include parallel measures of tissue and function when testing ART3 and myostatin as longitudinal markers.

## L12b | A prediction with independent data

**13:17–24 prediction, 13:26 result.** The [KNIGHT study](../measured/) motivated a prediction of lower ART3 with estradiol plus antiandrogen treatment, especially where testosterone falls most. The separate [Australian study](https://doi.org/10.1038/s41591-025-04023-9) randomized 40 people starting estradiol to cyproterone acetate (CPA) or spironolactone, 20 per group. Testosterone fell below 2 nmol/L in 20/20 and 9/20 respectively. Here are six-month minus baseline Olink estimates in NPX with adjusted P in parentheses. The final column uses a separate mixed model with log total testosterone.

| Marker | CPA + estradiol | Spironolactone + estradiol | Per unit ln testosterone |
|---|---:|---:|---:|
| **ART3** | **−.294 (.011)** | −.225 (.171) | +.091 (.0024) |
| **MSTN** | **−.449 (.011)** | **−.499 (.0016)** | +.148 (.00037) |
| RGMA | −.093 (.585) | −.115 (.427) | +.021 (.499) |
| EDA2R | +.194 (.097) | +.015 (.908) | −.048 (.109) |
| PHOSPHO1 | −.054 (.755) | −.070 (.579) | +.024 (.406) |

The ART3 prediction holds directionally. In the spironolactone arm the estimate is −.292 among those reaching the testosterone target and −.141 among the rest. Both subgroup adjusted P values exceed .67. Target attainment was not randomized. Neither time comparison by itself tests a difference between the randomized treatments. There was no untreated group. The two testosterone exposure profiles alone cannot separate direct androgen effects from estradiol, body composition or other effects of the drugs.

**Why this pair matters.** ART3, MSTN and RGMA are the three proteins lower in both SBMA screens among the 40 selected markers. They also fall in the project's [ALS comparisons](../../als_comparison/), with different evidence for diagnosis and change over time. In the new intervention study, ART3 and MSTN are the only two of the 38 available SBMA markers meeting the authors’ assay-wide threshold with CPA. Only MSTN meets it under spironolactone. One should not assume a universal decline with androgen deprivation. In [physically active men starting prostate cancer treatment](https://pmc.ncbi.nlm.nih.gov/articles/PMC8770993/), Table 2, testosterone fell from 467 to 9 and 10 ng/dL at weeks 6 and 24. Myostatin by serum ELISA stayed at 3.53, 3.52 and 3.56 ng/mL (P=.99). That small study cannot establish equivalence. Different regimens, activity, age, matrix and assay forms could matter.

## L12f | A control that changes the interpretation

**13:30–36, prompted by the candidate results.** The [SBMA screens](https://insight.jci.org/articles/view/176383) compared male samples. In the external UK Biobank reference, **39 of the 40 targets are higher in men**, 38 at P<10⁻⁵. MEGF10 has the lone negative coefficient. Among 2,663 other covered targets with unique matches, 1,491 have a positive coefficient and 1,186 a positive coefficient at P<10⁻⁵. The reference table is selected for associations with at least one of age, sex and BMI. Shared tissue sources and assay selection are plausible. These comparisons do not allege sex imbalance in the original screens.

Of the 30 proteins outside the panel closest to ART3 on their UKB sex coefficient, **all 30 fall under both regimens** and 15 fall at least as far with CPA. Their median CPA estimate is −.292. Expanding to 100 neighbors gives −.295. Thus the ART3 change carries limited specificity for a particular tissue or mechanism. The Australian investigators already found a relationship between sex-associated proteins and hormone treatment in general (Fig. 3). Here the question is what this implies for a panel selected independently in SBMA.

| Test of generality | CPA | Spironolactone |
|---|---:|---:|
| Negative estimates, all 5,279 | 3,716 | 4,040 |
| Negative estimates, 38 matched SBMA hits | 32 | 34 |
| Sign agrees with SBMA, of 38 | **9** | **7** |
| Rank correlation with NIH case–control effect | −.277 | +.143 |
| Rank correlation with UCL case–control effect | −.273 | +.061 |

MB and MYLPF lack exact trial matches. Three of the 38 decrease in SBMA and the other 35 increase. Much of the sign disagreement follows from the margins. The three decreases and the common direction of EDA2R do **not** support an overall match between SBMA and this intervention. Across 2,589 co-measured proteins, even the sign of the rank correlation can vary by site and drug. [All comparisons](profiles.csv) · [Neighbor checks](neighbors.csv)

## L12a/e | Alternative explanations

* **Initial clue, 13:17–18.** [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), Results around Fig. 2, already discuss expression in testis. In the [KNIGHT kidney supplement](../measured/methods.md) File 2, rows 405 and 694, two ART3 reagents show small positive estimates of about .080 and .069 with testosterone (adjusted P=.055 and .077). Their correlations with change in testosterone in the pooled groups are +.355 and +.442. Neither arm comparison passes multiplicity correction. The two reagents are related measurements. The pooled results have [sample-count uncertainty](../measured/). A non-testicular contribution is plausible. Muscle origin remains unproved.
* **Correlated exposures.** Australian ART3 is also lower with higher log estradiol (−.138, adjusted P=.021) and percentage fat (−.046, .034). Separate models do not isolate mediators. In the same paper’s UKB analysis, the ln testosterone coefficient for ART3 is +.083 in men and −.014 in women. For MSTN it is **−.034 in men**, opposite the intervention association. These are age- and BMI-adjusted cross-sectional comparisons, with overlapping UKB samples elsewhere in this sprint.
* **Post hoc lead, 13:26.** The EDA2R coefficient per unit log prolactin is +.192 (adjusted P=.034). Prolactin rose much more under CPA. Breast volume is also associated with EDA2R in a separate screen (adjusted P=.044). The multiple outcomes, joint changes and weak arm evidence make a direct prolactin explanation speculative. The candidate analyses use the paper’s within-model adjustments. There is no extra adjustment for selecting the model, source or question.

**Impact today.** L12a 3/10. L12b/f 5/10 for trial measurement. L12e 2/10 for an exploratory association and L12g 3/10 for reuse of the source. High confidence in the tabulated comparisons, limited confidence about mechanism or applicability to SBMA. **Potential 7/10** if archived serial SBMA samples show a time-locked response to randomized androgen manipulation independent of lean tissue changes. The discriminating comparison would include an early sample, later quantitative muscle and function measurements, hormone concentrations, treatment assignment, and blinded same-assay measurements of ART3, MSTN, RGMA and endocrine controls. Keep early pharmacodynamic change distinct from later clinical change.
