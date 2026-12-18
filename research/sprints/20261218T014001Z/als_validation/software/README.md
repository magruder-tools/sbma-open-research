# P56 · Can the posted ALS feature search distinguish signal from noise?

**2026-12-18, 14:20–14:29 UTC · AI-assisted · preliminary reproducibility check.** Ten of the 17 proteins finally selected in this ALS study also appear in the 40-protein SBMA comparison. Before building an SBMA experiment around this selection, separate a software question, the choice of a model using evaluation cohorts, and how strongly the fixed features actually discriminate. This note tests the first two issues.

**P56a · At the documented caret version the posted fitness expression fails a synthetic positive control.** A forest with an extremely strong synthetic signal had a best tuning AUC of 0.9885. An all-noise set gave 0.4913. Both returned **negative infinity** for the fitness value requested in the released code. This is a property of the posted recipe. We have no execution log, fitted object, exact production environment or evidence that this specific code path generated the paper's selections. Any conclusions about the actual search require those checks.

## What was inspected

* Chia et al., [Nature Medicine](https://doi.org/10.1038/s41591-025-03890-6), [accessible text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12532604/), Fig. 4, Extended Data Table 5, Methods paragraphs beginning “We used ‘caret’”, “Ten supervised machine learning algorithms” and “The random forest model was further tuned”. The paper specifies caret 6.0-94, 36 original features, 5-fold CV repeated 10 times, 25 generations of 500, and final mtry 11. **It explicitly discloses using performance in Testing and both external sets to select the model.**
* [Public release 18894683](https://doi.org/10.5281/zenodo.18894683), [ML notebook](https://zenodo.org/records/18894683/files/2026-02-20_Readme_03_ML_ALS-FTD_incl_sensitivity_analyses_FOR_PUBLICATION.ipynb), MD5 `9ea8994425be22561b6f8018742aae39`. Zero-based cell 18, search `fitness_function`, `myFolds`, `ga_model@solution`. Cell 22, search `test_ukb_priority`, `weighted.mean_F1` and `training_new2`. The R steps are documented alongside batch instructions and downstream outputs. Their presence does not establish what ran.
* [caret 6.0-94 source](https://cran.r-project.org/src/contrib/Archive/caret/caret_6.0-94.tar.gz), SHA256 `2715e83ca260bb739cd926a55b0d2da1e3f6308b17b56862466e738d930d29a8`. Inspect R/postResample.R lines 164–180, R/train.default.R around 647–655, R/createDataPartition.R around 167, 220 and 287–340 and R/trainControl.R near 51 and 98–103.
* [GA 3.2.4 source](https://cran.r-project.org/src/contrib/Archive/GA/GA_3.2.4.tar.gz), SHA256 `e59f6638534e858eeac541efd774046ef3db130345999a374b6ce6dfbab081bd`. R/ga.R 415–424 collects unique masks tied for the maximum. GA version choice here is an assumption.

## Direct test of the scoring and folds

1. The fitness function requests Accuracy from a training call that supplies `twoClassSummary`. The latter returns ROC, sensitivity and specificity. caret warns and changes the metric internally to ROC. No Accuracy column appears. A separate `max(model$results$Accuracy)` in the outer fitness then takes the maximum of NULL. R warns and returns −Inf. A nearby comment refers to ROC. An unposted change to the return expression alone could resolve this problem for ordinary nonempty subsets.
2. The notebook passes default `createFolds(..., k=5)` indices into `trainControl(index=...)`. The indices are normally assessment rows. The control uses them as the training rows, and their presence overrides generation of repeated folds. The synthetic test with the study class counts gives **5 tuning splits per setting trained on 98–99 rows and assessed on 393–394**. Each row appears in one training split. Removing the custom index produced 50 splits with 393–395 training rows and 40 training appearances per row. **All 492 rows enter each final fitted forest.** These issues concern subset choice, tuning and validation. They imply no reduction of the final training sample to 98.
3. Two controls ran 50 splits on the signal data. Requesting and reading ROC gave 0.9913. Using a summary that supplies Accuracy gave 0.9657. The deliberately retained diagnostic column `max_accuracy` is still −Inf for a ROC-only fit. Read the valid score under `metric_max`. See [test](check.R) and [aggregate output](synthetic.csv).

## P56b · Can a search finish despite this?

**Yes in an isolated test.** [Simulation](ties.R) replaces every nonempty subset's evaluation with a constant −Inf. It preserves the empty-mask return of 0, which would outrank −Inf. No empty mask arose. With the posted seed and search settings GA 3.2.4 completed 25 iterations, reported a best value of −Inf and returned **481** masks. A constant 0.7 also returned 481. A meaningful control rewarding agreement with a known target returned five solutions, matching 31 of 36 target bits. Across three seeds and both R and Rcpp settings there were 469–482 solutions with the failed objective. [Full results](ties-3.2.4.csv)

This isolates the optimizer. The simple functions consume different random numbers from fitting forests. The 481 is **not an estimate of how many masks the investigators obtained**. The notebook includes an empty mask exception and ordinary one-column data-frame subsetting can also behave differently for a singleton. This test covers the multi-feature branch. No training-set search was replayed on patient data.

## What an SBMA investigator can use

The code goes on to assess candidates in all three evaluation cohorts. The posted priority filter restricts UK Biobank false positives to <500 and false negatives to ≤3, then sorts survivors by descending sample-count-weighted mean F1. With 23,614 of 23,782 evaluation rows, the UK cohort would supply **99.29%** of this weight. The degree of adaptive selection depends on how many viable candidates were compared. Independent people can still provide a selection set when their labels help choose the final rule. Treat the released results as useful development evidence. Do not assume an untouched estimate of incremental discrimination against a close lower motor neuron mimic.

**Current impact 6/10**, chiefly for deciding whether to carry this feature search into a new biomarker study. High confidence in the software behavior under the specified conditions, low confidence about the historic run. The paper's observed discrimination may still reflect a large biological difference. The strongest alternative is that working code, package versions or inputs differed from those posted. The smallest audit is a machine-readable record of the actual fitness values and fold sizes, number of candidate subsets and selection metrics, with versions and production code checksum. An independent next test would freeze the rule and threshold before seeing a source-balanced cohort including genetically confirmed SBMA and clinically relevant mimics.

## Reproduce on synthetic data

Use a separate R library with the cited caret and GA sources. Other tested versions were R 4.5.0 on Linux, randomForest 4.7-1.2 and pROC 1.18.5. The notebook references R 4.3.2. No source cohort data are needed.

```sh
mkdir -p rerun
R --vanilla --slave -f check.R --args rerun
R --vanilla --slave -f ties.R --args rerun
```

Expected invariants include the absent Accuracy field with twoClassSummary, the two different ROC values, five vs fifty splits, and full training size for the final fit. Exact optimizer counts can vary with versions. Forecast of the software discrepancy recorded at 14:20 UTC before opening the package source, synthetic results at 14:24–14:28, and the tied-search test was motivated by that observation.
