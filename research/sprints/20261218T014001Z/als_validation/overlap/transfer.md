# P55d–e · How much of an ALS signal carries over to SBMA?

AI-assisted, exploratory · 18 December 2026 UTC · [Original ten-protein check](README.md) · [Data and assumptions](bound.md)

**An ALS model can improve against its own controls and still move in the same direction in SBMA.** An ALS-only ranking placed 14 of the 40 SBMA proteins among its first 17, forcing NEFL into the first position. Even omitting all 40 left some evidence of a common signal. This makes SBMA an important challenge group for training and evaluation. It does not establish an error rate among people with SBMA.

## P55d · Put the fitted weights to work

**Prediction 15:07, result 15:11.** After seeing [P55a–c](README.md), we expected the protein part of a multivariable linear score trained for ALS to increase in both SBMA samples despite retaining NEFL. Use penalized logistic regression with age, sex and tube and evaluate linear scores before the logistic transformation. The coefficients on unstandardized protein measurements can be multiplied by the published SBMA case–control effects. Sum these products. A common offset within each study cancels. This assumes like assay scales. An additive disease-by-batch difference could still dominate.

| Proteins in the model | ALS Testing AUC | ALS AUC vs neurological controls | NIH score shift | UCL score shift |
|---|---:|---:|---:|---:|
| NEFL | .959 | .918 | −0.51 | −0.83 |
| Common ten | .930 | .854 | +6.99 | +6.42 |
| NEFL and common ten | .970 | .958 | +4.97 | +4.54 |
| NEFL and remaining six | .963 | .937 | +0.19 | −0.72 |
| All 17 | .973 | .951 | +5.20 | +4.55 |

AUC uses the complete fitted model on the public Chia evaluation groups. SBMA columns give only the **protein contribution**, in linear predictor units. The NIH age difference would move +4.97 to +5.02 for the combined model, assuming the same tube, all male. For UCL the input effects are from repeated models. For neither site do these numbers represent risks, mean probabilities or counts classified as having ALS. Different models can have different coefficient scales. The original authors’ random forest is nonlinear and cannot be assessed in this way.

- ART3 contributes the most. Removing its contribution without refitting still gives +1.90 and +2.02 with the 11 proteins. Refitting after removing any one of the ten gives minima +2.11 and +2.31. Adding just one of the ten to NEFL gives a positive shift in both groups for nine of ten choices. EDA2R is the exception.
- Across both main models with 11 or 17 proteins, using Training men or a single tube type, and varying the penalty across six levels, the shifts remain positive. Separately, for the two primary all-Training fits each individual effect could be scaled anywhere from 0.5 to 1.5 times its current value and the summed shift would still be positive. The first possible sign change under symmetric relative perturbations is the absolute summed shift divided by the sum of absolute contributions. The smaller of the two sites' tolerances is .563 for 11 and .564 for 17.
- The [conditional bound](bound.md) on strictly ordered NIH pairs falls to .467 for the jointly fitted 11 and .400 for all 17. The fitted coefficients need not agree in sign with individual case differences. Group shifts coexist with substantial uncertainty over rankings and immense uncertainty over thresholds.

## P55e · Avoid selecting the ten on SBMA

**Prediction 15:11, result 15:13.** Only require unique matching names across the two studies. Keep NEFL, rank all others by absolute t for ALS in Training, adjusting for age, sex and tube. Fit on Training, unaltered by any SBMA effect estimates. This test was conceived after the P55d result. The evaluation sets had also been examined before this analysis.

| Size | SBMA 40 in model | Testing AUC | NIH shift | UCL shift | NIH shift after excluding 40 and reranking | UCL after exclusion |
|---|---:|---:|---:|---:|---:|---:|
| 2 | 0 | .985 | −0.14 | −1.08 | −0.14 | −1.08 |
| 5 | 2 | .977 | +2.73 | +1.59 | +0.16 | −1.02 |
| 10 | 7 | .977 | +2.98 | +1.95 | +2.14 | +0.19 |
| 17 | 14 | .975 | +6.50 | +4.45 | +2.81 | +0.76 |
| 30 | 22 | .974 | +6.14 | +4.42 | +3.32 | +1.47 |
| 50 | 28 | .966 | +6.63 | +5.67 | +3.84 | +1.26 |
| All 2,857 | 40 | .946 | +6.73 | +6.37 | +2.96 | +2.11 |

The predicted attenuation in very large panels held as a fraction of total absolute contributions, with exceptions, but failed for unscaled shifts. The two-protein model adds ALDH3A1. This exception has a major assay caveat, with 0% above detection in UCL and 96.7% in NIH ([P18](../../als_effects/)). It emerged from comparing many alternatives. Do not choose a test on that AUC.

When we resampled Training within case, sex and source strata and repeated selection, both shifts were positive in **499 of 500** size-17 fits, and in 433 without the 40. Sizes 10, 30 and 50 gave 500, 500 and 500, or 289, 474 and 468 without the 40. EDTA-only training without the 40 gives a negative UCL shift at size 17. Repeated fitting quantifies only variation within these Training strata. It does not resample SBMA, change the assays or address the overlap between previously examined and current effects.

**Judgment, both checks 6/10.** High confidence in the calculations. Moderate confidence that much of this ALS plasma signal reflects a broader neuromuscular phenotype. Low confidence in the transport of any absolute score. The similar protein shifts already reported across conditions motivate this test. Calibration, tissue source, treatment effects and selection all remain open. Freeze the models and compare their false-positive rates in contemporaneous SBMA, progressive muscular atrophy and other symptomatic controls, at the same ALS sensitivity. Require balanced sample handling and an equally adjusted NEFL comparison.

## Reproduce

Use the files and Python versions in [P55 methods](bound.md), run that sequence first, then run

```sh
python -B transfer.py chia.tsv sbma.xlsx rerun
python -B selection.py chia.tsv sbma.xlsx rerun 500
```

[Fixed lists](transfer.py) use C=1 as primary, with .001, .01, .1, 10 and 100 for sensitivity. Primary evaluation AUCs are checked against P55c. [Reselection](selection.py) uses the adjusted absolute t order from a separate least-squares fit per protein, with the same covariate set. It uses C=1, sample SD scaling, sizes 1, 2, 5, 10, 17, 30, 50, 100, 200, 500, 1,000 and the complete set. Further tests exclude either the 40 or all original panel members except NEFL and retrain by sex or source. Bootstrap seed 551812. All models train only on the ALS study. The scripts create aggregate tables locally. No clinical use.
