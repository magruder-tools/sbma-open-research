# T19 | How much higher is testosterone in SBMA?

**AI-assisted, preliminary · 18 December 2026 · Human serum, published aggregates.** The sign of one comparison survives several objections. Its precision, reference group and use as a general rule are much less secure.

The frequently repeated **“almost 100 ng/dL”** has two plausible numerical sources in two different diseases. It should carry a population, assay and measurement schedule when cited. In [Rhodes et al., Brain, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/#T3), 57 men with SBMA averaged 621 ng/dL versus a printed external reference of 520. Even omitting every high value above 950 ng/dL leaves a case mean above 540 under the table's assumptions. The simple unequal-variance P value is about .006. The printed mark indicates P<.0001.

## T19a · The test changes the precision

Rhodes et al. Methods, Statistics, and Table 3 including notes were inspected. For the **hormone** rows the footnote names Wu and Litman. The NHANES series of 1,480 men is for the biochemical comparisons. The Methods mention one- and two-sample t tests, with Satterthwaite's method if necessary. Which test goes with each line is unclear.

| SBMA minus printed comparator | Difference | Welch 95% interval | Approx. P | Printed criterion |
|---|---:|---:|---:|---:|
| Total testosterone, ng/dL | +101 | +30.5 to +171.5 | .00578 | <.0001 |
| Free testosterone, ng/dL | +4 | +1.99 to +6.01 | .000197 | <.0001 |
| Dihydrotestosterone (DHT), ng/dL | +19 | +12.94 to +25.06 | <.0001 | <.0001 |
| Androstenedione, ng/dL | −21 | −39.93 to −2.07 | .030 | <.05 |
| Estradiol, pg/mL | +22 | +13.76 to +30.24 | <.0001 | <.0001 |

These calculations use 57 cases and, for illustration, 1,880 controls, the upper count given. Using 1,102 or 1,612 controls with the printed SEs hardly changes the Welch results. The free testosterone row is particularly sensitive to rounding. The total testosterone result remains far from .0001 across the tested rounding corners. A fixed reference gives .00554. A pooled variance estimated as if these were simple random samples with 1,880 controls gives **.0000223**, compatible with the mark. Applying that pooling uniformly would instead give P=.225 for androstenedione.

Pooling uses the sample sizes to infer SDs from SEs, then imposes common variance. It is questionable for unlike cohorts with survey weights and visible variance differences. We cannot identify the actual calculation from these summaries. [All tests and rounding checks](historical_tests.csv). **5/10** for evidence synthesis. High confidence in the alternative arithmetic, low in assigning a particular model to the authors. Request the comparator, effective sample size, units, assay and test for each row.

### Does the high tail explain the total testosterone gap?

The 9% above 950 corresponds to five of 57. The 4% below 240 corresponds to two. If these use a common sample and simple means and SEs, removing all five high readings yields an outer interval **540.51–578.00 ng/dL** for the retained mean. The range alone puts it above 529. The SD bound comes from the between-group sum of squares, then from reserving the reported minimum, maximum and low count. Remaining observations must supply at least the sum of squared group totals divided by group sizes. All constraints allow rounding. Endpoints may be conservative. [Derivation in code](historical.py) · [Upper-tail checks](retained_bounds.csv). This evaluates point means only. Removing high values selectively can itself introduce bias.

The [NIH dutasteride trial, Table 2 and notes](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#T2) gives an internal check. Pooling its two baseline groups of 25 yields **626 ng/dL, SD 262.8** versus 621 and an implied SD about 264.2 in the recruitment paper. Trial samples followed an overnight fast. Baseline testing used mass spectrometry for total testosterone and equilibrium dialysis for free testosterone. Follow-up assays differed. The two publications overlap. This is no second replication. [Pooled calculations](trial_baseline.csv) · [Visit schedule](../T18/)

## T19b and T19b2 · Which controls were these?

* [Wu et al. 1995, abstract, PMID 8672990](https://pubmed.ncbi.nlm.nih.gov/8672990/) describes 1,127 older control men, mean age 69.9, with early morning fasting samples. The SBMA table cites 1,102. [Litman et al. 2007, abstract, PMID 17506868](https://pubmed.ncbi.nlm.nih.gov/17506868/) describes a Boston community survey of adults aged 30–79, including 1,899 men providing blood. The SBMA table cites 1,612–1,880. The full original control tables could not be verified. Neither abstract lists androstenedione. The NIH mean age was 53. I could not verify individual matching or the exact age standardization.
* The printed references of 26 ng/dL DHT and 38 pg/mL estradiol look surprising next to [a later Boston study, Tables 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3219794/#T1). DHT subgroup medians of 1.2–1.3 nmol/L correspond to about 35–38 ng/dL. Estradiol subgroup medians of 66.4–83.7 pmol/L correspond to about 18–23 pg/mL. Separate analyses of overlapping Boston samples give [weighted estradiol means 23.0–25.6 pg/mL](https://pmc.ncbi.nlm.nih.gov/articles/PMC2435644/) and [23.5 pg/mL overall](https://pmc.ncbi.nlm.nih.gov/articles/PMC3667256/). These latter studies describe mass spectrometry for estradiol. They are not the exact cited table.
* **Unresolved, no correction proposed.** Interchanging the two printed numbers purely as a sensitivity test would change +19 to +7 for DHT and +22 to +34 for estradiol. Other cohorts, assay methods, medians versus means and multiple subsets could account for this resemblance. **3/10**, low confidence in any transfer or labeling explanation. Recover both exact control rows with their SEs before assigning them.

## T19d · A striking coincidence across two diseases

[Steinmetz et al., Introduction, paragraph on increased testosterone, ref. 14](https://pmc.ncbi.nlm.nih.gov/articles/PMC9217903/) mentions almost 100 ng/dL higher testosterone in SBMA. [The earlier Ulm dissertation, p. 8 immediately before §1.4](https://doi.org/10.18725/oparu-37992), uses that magnitude in the discussion of **Brugada syndrome**, with a direct citation to Shimizu. [Shimizu et al., 2007 abstract](https://pubmed.ncbi.nlm.nih.gov/17394456/) reports 631 versus 537 ng/dL in 48 Brugada cases and 96 age-matched controls, a difference of **94**. This cannot independently corroborate the NIH SBMA difference of **101**. We inspected the two Ulm texts and the Shimizu abstract. Authorial intent is unknown. [B06, separate Ulm product and unit check](../hormones/)

**4/10** for citation provenance, high confidence in which disease each numeric comparison describes. Cite Rhodes directly for its limited comparison and use studies with contemporaneous matched measurements for the size of a disease effect.

## Test sequence and rerun

Times UTC. After reading the marks at 04:20 the analyst predicted Welch near .006 and that pooling could reproduce the total testosterone mark. At 04:26 after seeing the Boston DHT comparison the analyst predicted estradiol near 26, subsequently found in some related results. At 04:29 after a tip about the thesis the analyst predicted a near-100 difference in Brugada before inspecting the Shimizu result. At 04:31 the tail forecast was a lower bound near 538–540. At 08:43 we challenged the possible transposition with companion papers and alternative assays. None of these were prospective clinical hypotheses.

Run `python3 -B historical.py` with NumPy, pandas and SciPy. [Transcribed aggregate inputs](historical.csv) and the baseline constants in the script are from the cited tables. No raw survey files or individual observations are distributed.

[Population comparisons and time-of-day checks, T19c–e and T20](survey.md)
