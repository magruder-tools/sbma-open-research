# W06 | What does an imaging deterioration flag miss?

AI-assisted, preliminary · 18 December 2026 UTC · Human trial summaries · Original prediction unresolved, weaker observation supported

In the previously untreated portion of JASMITT-11DB, **at least 23 of 84** dosed participants had a lower swallowing questionnaire score by treatment end without reaching the trial report's first-swallow imaging threshold for deterioration. The threshold was calibrated to select a relatively small fraction of placebo changes. Counting any questionnaire decline is more permissive. This is a warning about comparing thresholds. It cannot establish that symptoms and imaging moved in opposite directions or that treatment made swallowing worse.

## What the trial actually measured

The Japanese regulatory files contain a patient measurement omitted from many accounts of the pooled imaging endpoint. I inspected the scans of [K106 Tables 2.7.6.2-8, -10 and -11, pp. 66, 69 and 71](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=30), the [baseline table and visit plan, pp. 57–62](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=21), and [K101 pp. 58–61, especially Table 2.7.3.3-32](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf#page=17). These refer to one trial. The first-swallow measure F is the scored percentage of barium left in the pharynx. S is the score after completing the swallowing sequence.

[K106 p. 58](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=22) counts 86 previously untreated participants randomized, of whom **42 in each arm received treatment**. This is the 84-person full analysis set used here. An earlier working label suggesting that 84 was the randomized total was incorrect. Treatment end includes discontinuation. The questionnaire is labeled Japanese SWAL-QOL total. The maximum observed was 70. I could not confirm which items or transformation were used. Conventional scoring links lower values to worse experience. The [SWAL-QOL measurement discussion in oculopharyngeal muscular dystrophy](https://pmc.ncbi.nlm.nih.gov/articles/PMC5397376/) distinguishes the 14 symptom items from other scales. [Banno et al., Supplementary Tables S4 and S7](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-sup-0001) report a symptom subscore in SBMA. Do not assume the trial's total is identical, or translate a one-point drop into a clinical event.

## Forecast and threshold check

**02:11:26 UTC, W06.** After seeing the general result in Japanese but before the distributions, I predicted at least one treated participant would have strictly lower F and a lower SWAL-QOL or higher Swallowing Disturbance Questionnaire (SDQ). **This could not be established.** The active group's F and SDQ median changes were both zero. Its SWAL-QOL median was −2. The available sign counts do not force any overlap. For placebo the three medians were −1.5, +1 and −1 respectively, with n = 42 each. The two halves required by each pair of medians could be disjoint.

**03:50:19 UTC, W06c.** An optional check kept the placebo means, sample SDs, extrema, medians and quartiles of change and all four F cutoff counts. Using half-points for F, integer questionnaire changes, quartiles at ranks 11 and 32 and an averaged median, each marginal histogram still allows exactly half changing in the chosen direction. This check tests selected marginal summaries. It does not establish that a particular joint dataset is possible under every visit and scoring constraint.

**03:45:41 UTC, W06b, post hoc.** I checked a weaker question after reading the responder table. The row with 14 of 41 active participants at a change of −4 or lower means **improvement**. My initial working reading of its direction was reversed. Use the deterioration row at **+2.5 points or more**. K101 pp. 58–59 says the response analyses were added after unblinding. This threshold came from the 80th percentile of week-24 placebo changes. No validated clinical threshold is implied.

| Treatment-end change | Active | Placebo |
|---|---:|---:|
| SWAL-QOL median, number contributing | −2, 41 | −1, 42 |
| Minimum number with lower SWAL-QOL | 21 | 21 |
| F deterioration flag | 8/41 | 10/42 |
| S deterioration flag | 8/41 | 11/42 |
| Minimum lower SWAL-QOL without F flag, F observed | 12 | 11 |
| Minimum lower SWAL-QOL without S flag, S observed | 12 | 10 |
| Minimum lower SWAL-QOL with neither flag, both observed | 3 | 0 |

For example, 33 active participants were observed without the F flag. At least 21 + 33 − 42 = 12 also had a SWAL-QOL drop. With both imaging measures the corresponding minimum is 21 + 33 + 33 − 2 × 42 = 3. This allows the missing observations to belong to different people. The lower bound of 23 across arms is at least 27% of the dosed group. At fixed week 48 the corresponding lower bound is 21. The two time points overlap.

**Stress test.** Switch from any SWAL-QOL drop to a drop of at least seven points, the lower quartile of change in the active arm. Even allowing ten at or below that quartile, the forced count without an F flag shrinks to **one**. The result is sensitive to threshold choice. If questionnaire declines are common measurement fluctuations, or if milder imaging increases are counted as stable, the original threshold gap could arise without any disagreement about change. The between-arm difference in SWAL-QOL change was −1.17 (95% CI −4.09 to 1.74) and in SDQ was +0.15 (−1.76 to 2.05).

## W06d | A second population in the same trial

**03:53 UTC, exploratory.** The paragraph below [K106 Table 2.7.6.2-11, p. 71](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=35) gives an additional SWAL-QOL contrast for previously treated participants. Reading the scan corrected an OCR error. It is **−5.11**, with a **90%** interval of −9.07 to −1.15. At fixed week 48 it is −4.21 (−7.97 to −0.45). This small secondary group had longer disease duration and more baseline residue, and its placebo group tended to have higher starting residue ([K106 p. 60](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=24)). It is separate here from the untreated group. Previous trial exposure means it should not be counted as independent confirmation of prior leuprorelin trials.

After seeing the contrasts I expected inverse-variance weighting around −2.25, near the margin of an illustrative normal interval. There were 20 previously treated and 84 untreated in the dosed sets. Exact previously treated questionnaire denominators were unavailable in this paragraph. Treating the strata as independent and converting the 90% half-widths to SEs with assumed t critical values 1.734 and 1.664 gives a precision-weighted estimate −2.32, approximate 95% range −4.74 to +0.10. The nominal interval can cross either side of zero under alternative critical values in the script. Weighting by the two dosed group sizes instead gives −1.93 (−4.40 to +0.55). At week 48 that estimate is −1.96. The between-stratum difference in contrasts is about 1.45 SE at treatment end. The source does not demonstrate a differential effect by prior exposure. This calculation is descriptive, selected from many secondary endpoints and sensitive to missing observations.

**Current impact 4/10 for W06b, 2/10 for W06d. Potential 6/10.** Confidence is high in the threshold arithmetic under common measurement populations and low in a clinical interpretation. The unsuccessful opposite-sign test has current impact 2/10. Ask for a masked cross-tabulation by visit and exposure group, with derived scale definitions, repeatability and numbers jointly assessed. Compare imaging and patient scores at matched control flag rates, then against prespecified patient-meaningful eating changes. [W07](challenge.md) addresses a different missed dimension, the number of swallows needed.

Run `python3 -B reports.py` with Python 3.10+. [Code](reports.py) · [Output](reports-results.txt). Optional `python3 -B reports_check.py` requires NumPy and SciPy 1.9+. [Code](reports_check.py) · [Output](reports_check-results.txt)
