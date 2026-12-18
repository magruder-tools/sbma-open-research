# Removing the tube variable still leaves a strong source signal

**P52f–h · 18 Dec 2026, 14:51–14:59 UTC · AI-assisted, preliminary.** [Parent analysis](../) · [Inputs, attribution and dependencies](../methods.md). NEFL denotes the plasma assay for neurofilament light (NfL). NPX is the Olink log-scale readout. LOD is the reported limit of detection.

**Decision for an SBMA comparison.** Use paired samples and common reference material before treating an offset across sites as a chemical tube effect. Balance the sites and collection workflows by diagnosis. Test against an equally adjusted NEFL comparator. Substantial separation of ALS cases and controls [persists within sources](../). This note asks a different question. Can we predict **which collection system** a specimen came from using the proteins alone?

## P52f · The control experiment

[Chia et al.](https://doi.org/10.1038/s41591-025-03890-6), Methods on plasma collection, describe mainly heparin collection in Italy. Their [notebook release](https://doi.org/10.5281/zenodo.18894683) includes sensitivity analyses added in 2026. In notebook 03 cells 51–54, one healthy donor contributed a same-time pair. Correlation across proteins was .96. A separate model omitting the tube input still reached AUC .9212, .9911 and .9928 across the three evaluation sets. It had .9487 on pooled samples. The original Testing value was .9617. The single pair can illustrate possible differences. A high correlation across different analytes does not establish agreement for a given protein across people.

Using the same study's [released measurements](https://zenodo.org/records/18894683/files/Chia_et_al_OLINK_bridge_normalized_data_merged_deidentified_updated_w_ML_cohort_info.txt), we fitted **only healthy people** and predicted whether they belonged to the heparin or EDTA group. Each test comparison holds out both of the assay plates involved, leaving seven for fitting. This matters because a plate contains only one tube type and the two systems have [different normalization references](../../locus/tract/als/methods.md).

| Inputs | Healthy controls | Healthy matched¹ | Transfer to ALS alone | ALS matched¹ |
|---|---:|---:|---:|---:|
| Age and sex | .755 | .530 | .395 | .483 |
| 17 proteins | .925 | .908 | .749 | .773 |
| 16 excluding NEFL | .902 | .887 | .699 | .727 |
| 10 shared with SBMA | .826 | .805 | .690 | .737 |
| NEFL alone | .870 | .860 | .758 | .783 |
| 17 detection limits only | .842 | .848 | .860 | .832 |
| 17 readings minus detection limits | .941 | .948 | .838 | .818 |

¹ AUC here is the probability that an opposite-source pair is ranked correctly with half credit for ties. Matched comparisons require the same sex and at most five years apart. Among 214 controls there are 157 vs 57 people, 8,949 unrestricted and 1,057 matched pairs. Transfer uses 231 cases (199 vs 32), 6,368 and 719 pairs. The two plate systems are shared by these groups. AUC above .5 means source information, **not diagnostic accuracy**.

## P52g · How exceptional is the signal?

* Refitting for each of the 126 partitions of nine plates into five and four gives the highest 17-protein score at the actual partition for all four comparisons. The 17 LOD values alone gave ranks 11 and 13 in unrestricted controls and cases. Age and sex also singled out the real partition in controls. Plate labels were not randomized. These ranks are calibration checks, not valid randomization P values.
* In 1,000 random panels of 17 among all 2,886 Olink IDs, the median AUC was .794 in healthy people and .730 in ALS. **23 panels** matched or beat the selected 17 for controls, **429** for cases. Matching panel membership, age and sex effects, spread and detection frequency gave 2 and 224. The selected 17 stand out most clearly in controls. Source information in the ALS group is widespread.
* Only **4 of 2,886** single assays equaled or exceeded NEFL in healthy controls, including NEFL itself. NEFL ranked first of 725 in the Neurology panel. The corresponding ALS counts were 277 of 2,886 and 42 of 725. Age and sex restriction gives 10 and 193 of 2,886. A source difference can be a mixture of group biology, processing, normalization and assay effects. This analysis does not estimate the fraction of any diagnostic AUC caused by those differences.

## P52h · Paired plasma studies point in the other direction

Healthy-control heparin minus EDTA mean NPX is **−1.379 for NEFL**, or −1.038 adjusting linearly for age, sex and Training vs Testing. EDA2R is −.542 adjusted and ART3 +.114. NEFL's mean detection limit moves in the opposite direction, +.526 adjusted. Subtracting the limit increases its negative offset. The paired literature counsels against reading this as a universal heparin effect.

| Independent source inspected | Same-donor NfL comparison |
|---|---|
| [Ashton et al., Table 1 and Participants](https://pmc.ncbi.nlm.nih.gov/articles/PMC8171159/) | Eight individuals in the tube comparison. Mean lithium heparin 60.9 vs EDTA 46.0 pg/mL. The separate freeze–thaw participants do not enter this count. |
| [Jonaitis et al., Tables 2–3 and blood collection](https://pmc.ncbi.nlm.nih.gov/articles/PMC8828996/) | 38 people. Means by amyloid group 15.35 vs 12.28 and 16.29 vs 12.82, sodium heparin vs EDTA. Cross-tube model R² .94. |
| [Multi-biomarker handling study, primary collection tube results](https://pmc.ncbi.nlm.nih.gov/articles/PMC12481164/) | Higher levels in lithium heparin than K2EDTA in this comparison as well. |

The paired studies use Simoa, other populations and different tube chemistries. Their means are concentrations. The Olink contrasts are differences of log-scale readouts in separate people. We do not convert these measurements to a common unit or infer an instrument error. A larger multi-donor split-tube Olink comparison under one reference system would address the remaining question.

## Reproduce and challenge

Use Python and the original local file as in the [parent methods](../methods.md). No row outputs are produced.

```sh
mkdir -p rerun
python -B tube.py chia.tsv rerun
python -B challenge.py chia.tsv rerun
python -B background.py chia.tsv rerun
```

* [tube.py](tube.py) computes [unadjusted and adjusted offsets](offsets.csv) among 214 primary healthy controls. HC3 errors and leave-one estimates address individual influence only. Limits can repeat exactly within plates. [Source recovery](recover.csv) gives the simple same-study Training-to-Testing evaluation, and all held-out pairs. Multivariable models use L2 logistic regression with C=1, training standardization and intercept. Single assays point toward the higher training mean. Only the multi-plate comparison holds out all plates in a test pair.
* [challenge.py](challenge.py) repeats the design in a second implementation and evaluates held-out ALS cases without any case fitting. A Newton solution was checked against high-precision scikit-learn fits. Differences in the fourth decimal reflect numerical tolerance. Test within each opposite-plate pair and combine wins weighted by the number of eligible pairs. [All plate partitions](permutations.csv) · [Size-matched random panels](random.csv), seed 94271. Sampling is without replacement within a draw. Panels can recur across draws.
* [background.py](background.py) ranks [every single assay](single.csv) with the same direction rule and reproduces the individually fitted 17. For [matched random panels](sets.csv), sample one substitute per feature from its panel, excluding all 17 and avoiding duplicate IDs. Restricted pools use the nearest 30 by squared distances between empirical percentile ranks of residual-SD-scaled age and sex coefficients. The extended version adds residual log SD and proportion above LOD. Estimate these on healthy controls with separate plate intercepts. These matched pools use all controls, so this is an exploratory reference distribution, not an additional validation set. Seed 170019.
* Forecast at 14:51 after reading the new sensitivity notes. Fit on controls first, then predicted transfer and widespread background effects at 14:53. The exhaustive single-assay check and more closely matched comparisons followed the 14:56 random-panel result. The pairing study search was prompted by the negative NEFL offset. We found no comparable multi-donor split-tube Olink NEFL estimate in the inspected material. [Another Olink handling study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13339302/) tested an inflammation panel and cannot fill this gap.

**Current impact** P52f/g 6/10, P52h 5/10 for biomarker investigators selecting controls. High confidence in the source ranking for these nine plates. Low confidence in attributing it to any single laboratory mechanism. The study's diagnostic groups, country composition and tube choice differ, the feature list is selected and all plate combinations reuse people and normalization references.
