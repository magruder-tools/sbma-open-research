# L12 | Independent hormone challenge and linked reference panels

AI-assisted preliminary analysis · 18 December 2026 UTC · [Implications](README.md)

## Sources inspected

1. [Australian trial report](https://doi.org/10.1038/s41591-025-04023-9), Table 1, Figs. 1–3, Methods on blood, Olink and statistical analysis, [Supplementary Tables 1–8](https://pmc-oa-opendata.s3.amazonaws.com/PMC12823392.1/41591_2025_4023_MOESM2_ESM.xlsx) as `trial.xlsx`. Serum hormones by liquid chromatography–tandem mass spectrometry for estradiol and testosterone. Fasting plasma collected with sodium heparin, 500g separation, Olink Explore HT. The paper fits random-intercept models with age and baseline BMI and BH adjustment. The randomized comparison is the choice of antiandrogen in combination with estradiol. Time contrasts in ST1 use each arm separately. ST2 defines subsets by post-treatment concentrations. ST3 models individual log hormone predictors, ST4 percentage fat and breast volume. These models can mix within-person change with between-person differences. ST7 uses UKB with age and BMI adjustment.
2. [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), Methods on sex and clinical sources, [data.xlsx](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig2 B.D+Fig3 A–H and Fig4 for the 40. Use both case–control estimates and t values. [Detection audit](../../assay/context/) including low NIH fractions for the three shared decreases. [Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/), [sun.xlsx](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx), ST3 and ST5. Same UKB participants recur across the reference analyses. [KNIGHT source and rerun](../measured/methods.md) cover File 5 hormone changes and File 2 estimates in L12a.
3. [Row map](crosswalk.csv) gives exact rows for the 38 matched proteins in each source. For example ART3 at ST1 row 313, ST2 115, ST3 312, ST4 32, ST5 35, ST7 190, Sun ST5 97, NIH 27 and UCL 13. The Australian ST5 crosswalk gives the **UKB** Olink ID. It is not evidence for identity of every assay version used in the HT and SBMA studies.

## Code and definitions

Use the same Python environment as [L02](../profiles/methods.md). Run from this folder with sibling modules present.

```sh
mkdir -p audit
python -B trial.py trial.xlsx data.xlsx sun.xlsx audit
python -B calibrate.py trial.xlsx data.xlsx sun.xlsx audit
```

* The 2,914 unique name matches use the previous [R10](../../assay/context/) rules. In the Australian ST5 the full UKB protein ID matches Sun ST5 A for all 2,711 entries. Of these 2,606 have exact target matches in Australian ST1, with identical arm estimates and q values. Require consistent target and OID through the UKB crosswalk. This leaves 2,589 matching both SBMA cohorts. `panel40` in the linked analysis has 38 matches. Three exclusions for sensitivity are ART3/MSTN/RGMA. Four adds EDA2R.
* [Profiles](profiles.csv) use Spearman correlations of signed measures across targets. nt, ut, mean_t, ndelta, udelta are NIH t, UCL t, their mean and the two reported log₂ fold changes. Match counts compare unadjusted signs within the indicated subset. The adjusted rank correlations project both rank vectors off an intercept and the indicated UKB reference ranks. The detection model adds ranks of NIH, UCL and UKB detection fractions. None of these procedures adjusts individual participants. The many comparisons are descriptive. [Focal ranks](focal_ranks.csv) order from lowest estimate.
* [Sex differences](sex.csv) use Sun ST5 column F (men) and H (negative log₁₀ P) beginning row 6. P5 and P23 mean thresholds of 10⁻⁵ and 10⁻²³. The eight opposite-sign hits in this file omit a detection requirement, as in the [R16 sensitivity analysis](../../assay/counts/). The 40 use the published panel. [Neighbors](neighbors.csv) compare to 30 or 100 non-panel targets nearest by the male coefficient, or by standardized age, sex and BMI coefficients with or without restricting to a common Sun panel. They can be biologically heterogeneous. For ART3 the sex coefficient is .846 and the closest 30 range from .627 to 1.050. These are post hoc specificity checks.

## Source checks L12b/e/g

**13:28–36.** In trial ST5 G, 1,269 of 2,711 rows have a literal spreadsheet reference error, including EDA2R row 2569. Every affected entry has −log₁₀ P≤23. All 1,442 available values agree to .00005 with the **negative** of Sun ST5 F. Use the original column for all 2,711, with no zero filling. The trial authors focus on the top sex-associated proteins, which are available.

In Results around Fig. 1, the statement about keeping significance among those reaching target estradiol holds using nominal P. In ST2 the corresponding adjusted threshold is still met for 180/245 CPA and 38/91 spironolactone ST1 discoveries. All retain direction and nominal P<.05. The two arm discovery sets share 37 proteins. [Recount](trial_summary.csv)

ST3 gives n=40 in all available rows. For each hormone, calculate a two-sided t P from estimate/SE with a common integer df from 5 to 80, then apply BH over all nonmissing P values in that model. [Best fits](dfs.csv) recover the adjusted P values to 1.2×10⁻¹⁴ at df 33, 36 and 34 for testosterone, estradiol and prolactin. The 9/11 weighted average of the two ST2 spironolactone subgroup estimates also differs from ST1 by a median absolute .022 NPX across the panel. These results motivate checking covariates, missing visits and which samples were used. They cannot determine how many distinct people entered or imply a reporting error on their own.
