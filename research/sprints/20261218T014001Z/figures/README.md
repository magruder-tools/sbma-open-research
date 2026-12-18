# How much independent support do the SBMA replication figures provide?

AI-assisted exploratory audit of figures and summary statistics in [Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383). Times are UTC, 18 December 2026. No participant measurements, mapped records, linked identities or source images are exported.

**Study-design decision.** Separate the two replication comparisons. The smaller UCL assay run has its own controls and supports lower ART3 and RGMA. The Nido cases were compared with the discovery controls, so this comparison cannot by itself distinguish a disease effect from a difference between recruitment sites or sample handling. Ask for analysis-specific record counts, a regression formula with its reference levels and the actual Nido effect table. For a new study, include cases and controls collected and processed together at each site.

## P28 · Study membership and sample counts

**Initial observation 02:55:34.** The Figure 3 comparison contains Nido SBMA cases, NIH controls and UCL controls. Table 1 gives 9, 15 and 12 respectively. The Statistics section describes adjusting for age and cohort. If cohort denotes the three study groups, the Nido indicator is identical to the case indicator in this comparison. With an intercept and reference-level coding, adding the case term to age and both cohort indicators cannot increase the model rank. No switch of reference level fixes this. The claim concerns that specific design. The exact fitted formula and sample frame are unavailable.

| Possible fitted comparison | What can be estimated |
|---|---|
| Cases from Nido, controls from NIH and UCL, age, full cohort indicators | Group mean contrasts. An additional disease effect separate from Nido has no unique estimate. |
| Same groups with age and one UCL indicator only | A case-versus-NIH difference at common age. Choosing the NIH indicator changes the comparison to UCL. |
| Same groups with age and no site indicators | A comparison to pooled controls under a common age slope. A Nido-specific offset remains inseparable from case status. |
| One control cohort at a time | A direct group comparison. A full cohort adjustment again makes the disease term redundant. |
| Include cases and controls from both discovery sites as well as Nido cases | A common disease effect is estimable using within-site contrasts. A distinct Nido disease effect is still inseparable from its site offset. |
| Use assay plate, matrix or batch indicators with overlap between groups | If the columns have full rank, these technical effects can be included. Adjusting for measured technical factors need not eliminate a recruitment-site effect. |

This can also be seen by centering all variables within site. In a pooled common-effect regression the centered disease column is zero for every Nido record. Nido data may help estimate an age slope or a variance, while the disease contrast relies on sites with both groups. If a full model includes a Nido-specific disease interaction, that interaction equals the Nido indicator.

[Rank calculations](results/design_ranks.csv) use the published group sizes and means with one within-group age sum of squares. These depend on the structure of the design. Changing the number of Nido cases from 9 to 10 would leave the rank conclusions intact. A random-site model, assumptions about site effects or prior calibration could permit other inferences. A model that drops redundant columns may still produce a coefficient, whose meaning depends on what was retained.

### Counting the plotted symbols

**Forecast 02:58:58, first count 02:59:47, checks 03:02:24 and 03:23:57.** On each principal component analysis (PCA) plot, count small symbols separately from the larger group center and the legend. Counts are shown as controls / SBMA. Some symbols overlap. The middle column is a count of separate colored shapes and the next estimates how many marks they represent.

| Panel | Separate small components | Estimated small symbols | Published group sizes | Origin centering error, x and y pixels |
|---|---:|---:|---:|---:|
| Figure 2A NIH | 14 / 15 | 15 / 15 | 15 / 15 | 0.26, 0.29 |
| Figure 2C UCL discovery | 12 / 42 | 12 / 49 | 12 / 19 people with follow-ups | 0.24, 0.66 |
| Figure 3A Nido comparison | **27 / 10** | **27 / 10** | 27 / 9 | 0.14, 0.25 |
| Supplemental Figure 1A UCL replication | 12 / 12 | 12 / 12 | 12 / 12 | 0.04, 0.15 |

A central question was whether Nido's plot would contain 29 control marks, from 15 NIH plus the 14 horizontal divisions seen in [UCL's ROC plot](../assay/README.md). It did not. Instead, the Nido panel shows ten small orange case triangles in addition to the larger orange center. This raises a count question. It does not establish ten distinct participants, a change in enrollment or the number actually entering the model.

In UCL discovery, the number of separated case symbols already exceeds the count of people, consistent with visits. The estimate of 49 case symbols fits the 49 vertical divisions in the ROC. The visible control count of 12 agrees with Table 1 and differs from the 14 horizontal ROC divisions. The [conditional 11/48 regression result](../ucl_design/README.md) adds another possible analysis set. Missing covariates, exclusions, distinct processing stages, controls with extra samples, hidden marks or different units of analysis could all matter. None of these clues establishes a nested sample flow.

**How the count was checked.** The code masks legends, identifies green and orange colors, closes gaps caused by the thin axis lines, then finds the interiors of shapes more than 2.3 pixels from their edge. It excludes the largest shape of each color and components smaller than seven pixels. Areas at least 1.7 times the median count as two marks. The alternative 36 settings vary closing width over 3–5 pixels, erosion over 2.1, 2.3, 2.9 and 3.1 and the area threshold over 1.55, 1.7 and 1.9. The modal counts in the table occur in 35, 29, 25 and 29 settings respectively. In the Nido panel 33 of 36 settings give 27/10 separated components before any doublet rule. Repeated measurements of one image do not provide confidence intervals.

If the PCA was centered with equal weight per plotted sample, the combined center of the small symbols should be near the dashed origin. With the primary settings, all absolute errors are below 0.7 pixel. Reweighting Nido's two small-symbol group centers to 27/9 gives 4.61 pixels of horizontal error. Reweighting UCL to 14/49 gives 4.06 horizontal and 3.02 vertical. **An adverse check matters here.** Treating the two *large* symbols alone as exact centers favors 14/49 in UCL. But that shortcut misses the known equal-arm NIH origin by 3.75 and 3.44 pixels. Rendering, overplotting and different center conventions limit the precision of both approaches. The code measures only aggregate spatial moments for the count check and does not convert PCA coordinates to scores. See [count sensitivity](results/PCA_sensitivity.csv) and [centering diagnostics](results/PCA_centering.csv).

**Current impact 4/10, potential 6/10.** High confidence in the conditional rank result. Moderate confidence in visible counts. Lower confidence about the sample flow. The immediate use is to avoid overstating independent replication or discrimination and to obtain a precise aggregate account of specimens and model rows.

## P09 · Why the NIH plot does not give the workbook fold changes

**Forecast 01:50:55, analysis 03:18–03:19.** The horizontal ticks in Figure 2B imply 47.568 pixels per log₂ unit. On that scale the extreme colored centers are about −3.95 and +4.88, outside the range of all 2,939 NIH workbook coefficients (−3.514 to +4.431). In Figure 2D, UCL's plotted range is −2.718 to +4.915 and its workbook range is −2.719 to +4.905.

Calibrating only the two horizontal extrema to the workbook yields 52.857 pixels per unit at NIH and 52.864 at UCL. This is close to UCL's 52.8 tick scale. Retain the vertical axes as printed. Compare all other detected red or blue peaks at least 3.5 units up the −log₁₀ P axis against the nearest workbook estimate. The following counts use three pixels as a matching tolerance.

| Panel | Printed x ticks with adjusted P | Recalibrated x with adjusted P | Recalibrated x with raw P |
|---|---:|---:|---:|
| NIH | 6/31 | 31/31 | 1/31 |
| UCL | 23/23 | 23/23 | 0/23 |

The NIH median distance drops from 6.05 to 0.33 pixel. Testing the inverse mapping finds a detected center near 31/35 NIH and 23/25 UCL expected nonextreme high points after recalibration. Overlapping points and label lines obscure some centers, and nearest-neighbor matches need not be unique. This pattern favors a display calibration explanation over a different regression. Use the workbook for effect sizes. The [earlier Figure 2E check](../protein-age/README.md) recovered the reported correlation from t statistics. See [tick fits](results/ticks.csv), [volcano checks](results/volcano_checks.csv) and [selected locators](results/focal_positions.csv).

**Current impact 2/10.** High confidence in the tick discrepancy. The production history of the figure is unknown.

## P29 · How large could the Nido effects be on the plotted scale?

**Forecast 03:01:50, result 03:19:34.** Figure 3B does not label individual proteins. Its rightmost detected red center corresponds to about +1.821 on the displayed log₂ axis. The value is stable across six marker-radius thresholds. If the 40 proteins are shown on this plot and the axes refer to comparable coefficients, all Nido increases would lie within that envelope.

Both discovery estimates for 15 of the 40 exceed this value plus 0.10. Ten still exceed the enlarged value after multiplying by 1.15, giving a ceiling of about 2.21. They are ACTN2, CA3, CSRP3, DUSP29, FABP3, MYBPC1, MYL3, MYLPF, MYOM3 and TTN. TTN's discovery values are +3.349 and +2.693. This challenges a literal expectation of similar observed magnitudes. The allowance is a sensitivity choice after the calibration finding, with no guarantee it captures a transformation or plotting difference. Neither the Nido point for TTN nor its uncertainty is identified.

The caption of Figure 3C describes log₂ change and mean ± SEM. The displayed axis reads “% of Control” and the plot uses boxes, whiskers and isolated points. Several values are negative. Dividing a log-scale laboratory signal by a control mean does not directly give a concentration ratio. The exact transformation is not specified for this panel. The separately described Supplemental Figure 1C also uses transformed values. Do not use box heights to infer Nido log₂ changes.

The 40 names in Figure 3C have 22 four-star, three three-star, 12 two-star and three one-star annotations. Between 22 and 24 high peaks are identified above −log₁₀ P = 4 in Figure 3B across radius thresholds. This is compatible with 22 four-star labels. It does not show that both panels used identical tests. The [comparison table](results/Nido_comparison.csv) aligns the printed label MYL11 with MYLPF in the workbook using the [UniProt Q96A32 synonyms](https://www.uniprot.org/uniprotkb/Q96A32/entry). [Radius sensitivity](results/Nido_peak_sensitivity.csv) gives the extremes and threshold counts.

**Current impact 3/10.** Moderate confidence on the plotted scale. Low confidence about true attenuation. Discovery selection, sampling noise, different age or specimen distributions and use of the original controls can affect these comparisons.

## P37 · The separate UCL replication panel

**Forecast 03:21:04, result 03:21:49.** The paper describes a separate UCL cohort of 12 cases and 12 controls measured on Olink Explore 1536. Thirteen of the original 40 markers were assayed and 10 reached nominal significance. In Supplemental Figure 1B, the horizontal ticks span 59.8 pixels per log₂ unit and the vertical ticks 47.16 pixels per −log₁₀ P unit. Follow the ten printed leader lines to a detected colored center. Below, use the less favorable P after moving each center five pixels toward zero on the vertical scale. The horizontal five-pixel allowance is about 0.084 log₂ units. These allowances concern reading the plot, not sampling uncertainty.

| Marker | Plotted log₂ change | Approximate P | Less favorable P × 1,536, capped at 1 |
|---|---:|---:|---:|
| ART3 | −1.64 | 4.82×10⁻¹⁰ | 0.00000094 |
| RGMA | −1.06 | 1.13×10⁻⁶ | 0.00222 |
| CA3 | +2.15 | 0.0000284 | 0.0557 |
| HSPB6 | +1.20 | 0.000867 | 1 |
| MSTN | −1.42 | 0.00528 | 1 |
| EDA2R | +0.89 | 0.00708 | 1 |

Under this reading only **ART3 and RGMA** clear an illustrative Bonferroni multiplier of 1,536. CA3 clears it at the central value and misses after the five-pixel allowance. At 40 tests HSPB6 and CA3 also clear 0.05, and at 13 tests MB joins them. These last two families depend on a prior SBMA selection. The full-panel check requires interpretable P values, complete inclusion of the tested family within 1,536 and accurate plotting of the vertical scale. The Figure 2B x-axis issue argues for confirming the exact table.

**18 December 2026, 09:55 UTC clarification.** Our earlier wording called this a separate run. The authors explicitly state that the second UCL sample used independent participants, in SBMA human samples on p. 11. Table 1 reports exactly the same two means and SDs for age as in both arms of the NIH discovery study. This could reflect matching, rounding or a reporting issue. It does not establish participant overlap. The replication result concerns case status only. It does not resolve detection in the discovery assay, disease specificity, a functional correlation or a rate of change.

**Current impact 4/10.** Moderate confidence. Use RGMA and ART3 as priorities for direct assay validation and an ALS disease comparator. Compare [the separate ALS functional-score evidence](../als_progression/README.md).

## P38 · Why the t-test stars and the volcano can disagree

**Forecast 03:22:53, result 03:23:19.** The Supplemental Figure 1C caption specifies a t test. EDA2R and MSTN have one star in panel C, conventionally 0.01 ≤ P < 0.05 if the strongest passing category was used. Even moving the panel B centers five pixels toward zero gives P ≤ 0.00904 and 0.00675 respectively. Other possible discrepancies lie within the chosen reading tolerance.

An additional age adjustment is one possible explanation. Suppose C uses a two-sided equal-variance comparison with d = 22, B adds a linear age term on the same 24 records, and the response scales are affinely related. Under the [linear age calculation](../protein-age/README.md), with a consistent orientation of group and age contrasts,

    t_adjusted = (t_simple − q r) √[21 / ((22 + q²)(1−r²))].

Here r is the age–protein correlation after removing group means. The age gap and within-arm SDs in Table 1 give q between 0.3221 and 0.3917 after rounding allowances. All ten center readings are feasible under this calculation. For EDA2R and MSTN the minimum absolute r to strengthen from the one-star bin to the plotted center is about 0.291 and 0.373 respectively. These are constraints under a hypothesis, with no fitted r from this cohort.

A different t test can also matter. With equal arm counts, unadjusted pooled and Welch tests use the same absolute t statistic but the latter can have between 11 and 22 degrees of freedom. Treating the volcano as a simple t test at 22 degrees and moving to the limiting 11 degrees gives P up to 0.0128 for EDA2R and 0.0102 for MSTN. The needed variance imbalance is unverified. Other explanations include missing values, transformations, an annotation convention or different fitted models. The source does not resolve the choice. See [replication readings and tests](results/UCL_replication.csv).

**Current impact 2/10.** High confidence in the conditional bounds, low confidence about the actual cause. Obtain the unrounded regression and t-test P values together with the response transformation before interpreting a threshold crossing.

## Sources and replay

- [Main article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11383357.1/PMC11383357.1.pdf), pp. 3–4, Table 1 and Figure 2A–E, p. 6 Figure 3A–C, pp. 11–12 Recruitment and Statistics. [Supplemental PDF](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf), p. 1 Supplemental Figure 1A–C. The plots are read at their embedded resolution. The program uses temporary copies and does not redistribute the images.
- [Supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), sheet `Fig2 B.D+Fig3` A3:H5864, with the two discovery sites only. C gives log₂ difference, F raw P and G adjusted P. The 40 names come from `Fig4` A:B. A separate numerical Nido or UCL replication results table was not found in these sheets.
- Run [analyze.py](analyze.py) with Poppler `pdfimages`, Python 3.12, numpy 2.3.5, pandas 2.2.3, scipy 1.17.0, openpyxl 3.1.5 and Pillow 13. The script checks SHA-256 for all three inputs. Different raster extraction or color-management builds may change image measurements.

      python analyze.py paper.pdf supplement.pdf data.xlsx new-results

A second execution from the three inputs reproduced all substantive results. In `ticks.csv` and `focal_positions.csv` numerical differences in two calibration or distance fields were no larger than 1.1 × 10⁻¹². Reproducibility of a reading does not establish what estimator produced the graph.
