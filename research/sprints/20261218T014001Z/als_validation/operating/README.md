# P53 · How often did an ALS panel flag people with other neuromuscular codes?

**AI-assisted preliminary reconstruction · 18 December 2026 UTC.** P53 forecast at 14:09 after reading the main performance summaries, initial counts at 14:12, selection cross-check 14:13, exact enumeration and sensitivity 14:38.

**P53a.** In [Chia et al., Nature Medicine](https://doi.org/10.1038/s41591-025-03890-6), “Validation of the machine learning model in independent cohorts”, the classifier correctly called 333 of 355 UK Biobank people with myopathy or neuropathy codes non-ALS. That leaves **22 of 355 positive, or 6.20%** (exact 95% binomial interval 3.92–9.23%). The UK Biobank Methods and the [analysis release](https://doi.org/10.5281/zenodo.18894683), notebook 03, cells 5 and 30, show a separate analysis for broad G60–G64 or G70–G73 diagnoses. The ordinary UKB controls excluded these codes.

**P53b.** In the main UKB comparison, the reconstructed positive fraction among controls is **157 of 23,601, or 0.665%** (.566–.777%). The ratio of these fractions is **9.32** (approximate log interval 6.04–14.37). Age, morbidity, coding, selection and other differences could contribute. This is a comparison of the reported diagnosis groups. We did not see UKB rows or adjudicate false positives. The broad code group cannot establish specificity for SBMA. The main set was also involved in model choice, which could favor its apparent performance. [Selection details and notebook checksum](../software/)

## Reconstructing the operating point

We inspected Fig. 4, Extended Data Table 5, [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12532604/) and the notebook. Fig. 4b caption specifies one exclusion from the neurological controls. Use 74 Testing controls (42 healthy and 32 neurological), not 75. The additional 32 contain 15 healthy and 17 neurological controls. “Controls” in the pooled denominator thus includes people with neurological disease.

| Comparison | Positive among cases | Positive among controls | Balanced accuracy |
|---|---:|---:|---:|
| Testing | 39/48 | 2/74 | .893 |
| Additional NIH set | 13/14 | 0/32 | .964 |
| UK Biobank | 10/13 | 157/23,601 | .881 |
| Pooled constraint | 62/75 | 159/23,707 | derived from 23,548 correct controls |

Enumerate all integer true- and false-positive counts matching the three rounded balanced accuracies for the 20-feature model. Balanced accuracy is half the sum of sensitivity and specificity. Require the first three rows to add to the two pooled counts. Only the displayed solution works. Within this sampled UKB mixture **10 of 167 positive calls (5.99%)** come from the labeled cases despite .991 AUC. The case fraction was only 13 of 23,614. This proportion among positives is specific to the sampling scheme. It gives no estimate of a clinic's predictive value. The UKB sensitivity interval is wide, 46.2–95.0%.

**P53c · Test the additivity assumption.** Repeated class predictions can differ when vote counts tie. See the [randomForest manual](https://cran.r-project.org/web/packages/randomForest/randomForest.pdf), predict.randomForest, Note 2. In a different analysis excluding NEFL, notebook cell 33 reports 238 pooled false positives versus 235 + 4 + 1 = 240 separately. The cause is unknown. Allowing two units of disagreement in the sum of absolute TP and FP count discrepancies in the main reconstruction gives 154–159 UKB false positives. Dropping pooled counts altogether and using only .881 plus the notebook cell 22 eligibility filter of <500 false positives and ≤3 false negatives gives 10 true positives and 148–194 false positives. Even the high end gives a 7.54-fold rate contrast. This last calculation assumes the filter was applied to these same predictions.

**AUC labels.** The Fig. 4b key gives .986 for the additional NIH set. The text, Extended Data Table 5 and notebook cell 36 support .998, with .9978 shown in the notebook. The fourth curve is described as an average. Cell 35 combines the sets by rows and computes an ROC on the pooled sample. The four displayed notebook values are .9617, .9978, .9913 and .9828. The arithmetic mean of the first three is .9836. Pooled AUC includes 82.52% comparisons between different sets, assuming all stated samples are used.

**6/10 now for comparator choice.** High confidence in the published 333/355 and in the arithmetic under the stated assumptions, moderate confidence in the precise UKB reconstruction, low confidence in transport. Intervals ignore model selection, relatedness and diagnosis error. A useful next audit would release only aggregate confusion tables by cohort, explicit tie handling and which thresholds were frozen before evaluation. A stronger test would enroll genetically confirmed SBMA and other lower motor presentations at the same sites with the [same-source NEFL benchmark](../).

Run `python -B enumerate_rates.py .` in this directory with Python 3.12 and SciPy. [Code](enumerate_rates.py) · [Counts and intervals](reconstruction.csv) · [Sensitivity](sensitivity.csv). The script takes aggregate literature inputs only. The log rate-ratio interval uses independent-binomial approximations and is descriptive.
