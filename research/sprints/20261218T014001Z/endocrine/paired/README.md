# H02 and H06 | What does a high hormone product add?

AI-assisted, preliminary human evidence and modeling · 18 December 2026, 08:47–09:08 UTC · [Italian prediction](../forecasts.md) · [US community reference](../)

The androgen sensitivity index (ASI) multiplies total testosterone (T) by luteinizing hormone (LH). Men with SBMA had higher mean T and LH than local controls in two cohorts. The two mean shifts account for the ASI gap to within a few units. **The size of the ASI gap supplies little extra evidence about how the two hormones are paired within individuals.** Altered feedback could itself raise both group means. These data leave that mechanism open.

## H02a and H06a–b | Decompose the gap

| Contrast | N, cases / controls | Mean ASI, cases / controls | Difference (95% Welch interval) | Difference after random re-pairing¹ | Pairing term |
|---|---:|---:|---:|---:|---:|
| Italy | 73 / 60 | 135.17 / 82.7 | 52.47 (26.77 to 78.17) | 53.57 | −1.10 |
| Japan | 109 / 21 | 158.5 / 110.6 | 47.90 (−7.91 to 103.71) | 53.58 | −5.68 |

¹ Expectation when matching T and LH at random **within each arm**. The mean of the products equals the product of the means plus the empirical covariance with divisor n. A symmetric decomposition attributes 17.46 of the Italian gap to the change in mean T at the midpoint LH and 36.11 to LH at the midpoint T. For Japan these are 22.56 and 31.02. Correcting for finite sample bias when estimating population components moves the two 53s to 53.60 and 54.12. The near identity to two decimal places was spotted after examining the tables. The re-paired contrasts could span 52.08–55.05 and 50.52–56.65 just from rounding.

Implied Pearson correlations of T with LH are .152 in Italian cases vs .317 in controls, .143 vs .375 in Japan. These point estimates require common denominators, arithmetic means and conventional sample SDs across all three rows. We lack the higher moments for reliable sampling errors. A random permutation of the observed margins has product-mean SD equal to the product of sample SDs times √(n−1)/n. This describes a hypothetical random matching process. Physiological coupling, age, shared measurement effects and sampling schedule can all change the correlations.

The two published P values, .0001 and .09, differ strikingly. A Welch calculation for the mean gives .00010 and .0898. The estimated difference between the contrasts is 4.57 (approximate 95% interval −56.36 to 65.50, P=.88). This does little to establish equivalence. The 89 Japanese cases without prior fracture alone averaged 166.7, 56.1 above the same 21 controls (−1.33 to 113.53). All subgroup checks reuse data. Skew, unspecified row-specific tests, possible matching or clustering and different assays limit these intervals. [Within arms](results/within.csv) · [Decomposition and rounding](results/means.csv) · [Tests](results/tests.csv) · [Between studies](results/cross.csv)

## H02b–d | Can a high fraction also arise without unusual pairing?

Querin reported **26 of 73 (35.62%)** above the 138 reference, median 109.2, SD 99.6. Compare several calculations for the Italian case arm.

| Calculation | Inputs fitted | Fraction over 138 | Product SD |
|---|---|---:|---:|
| US survey | Age mean and SD only | 19.68% | 75.63 |
| Independent lognormal hormones | T and LH means and SDs | 34.96% | 88.26 |
| Independent gamma hormones | Same | 36.74% | 88.26 |
| US survey, observed pairs | Age, T and LH means and SDs | 35.47% | 90.23 |
| Same calibrated survey, independently drawn T and LH | Same | 35.49% | 88.26 |
| Independent within age decade | Same | 35.46% | — |

The lognormal model predicts median 109.00. Adding the reported product mean to fit log covariance gives SD 99.13. That approach fails badly for Italian controls (78.36 vs 43.8) and overshoots both Japanese SDs. The gamma result uses numerical integration in both directions. Under independence the SD depends only on component first and second moments.

The US comparison starts with 2,168 men aged 27–78 and exponentially tilts CDC phlebotomy weights. Only the first row retains the community hormone distribution. Subsequent calibrations deliberately introduce the Italian case component shifts. **This is a check for redundancy. It cannot validate the case prevalence independently.** It also cannot recover the unreported local control percentage. The paired calculation has effective weight-based n 867 and largest weight 0.52%. Deleting one sampling unit at a time and refitting yields a conditional survey SE of 0.98 percentage points, ignoring uncertainty in the Italian targets. The median and product were excluded from this calibration.

* Restricting to no recent prescriptions gives 35.14%, to printed case hormone ranges 34.83%, and to fasting mornings 36.37%. Matching hormone means alone inflates T SD to 19.63 and gives 26.77% high. The other populations transfer poorly. Reweighting to Japanese case moments gives mean ASI 135.5 vs the observed 158.5. Some restricted fits concentrate on a few records or fail.
* In a deliberately extreme sensitivity test we kept artificial margins fixed on 40, 80 or 120 equal-probability bins. We optimized how much mass had product above 138 subject to successively fixing the mean, SD and the fraction at or below 109.2. At 120 bins, even with all three constraints, both lognormal-like and gamma-like margins permit roughly **8% to 50%** above 138. These continuous masses illustrate non-identification. They need not obey the actual sample size, support or other clinical counts. The near match around 35% depends on relatively ordinary joint distributions.

[Lognormal](results/lognormal.csv) · [Gamma](results/gamma.csv) · [All calibrations](results/reweight.csv) · [Conditional uncertainty](results/jackknife.csv) · [Extreme couplings](results/transport.csv)

## H06c–d | What else is identifiable?

**Italian controls.** With 60 observations all in the LH interval 1–8, the maximum sample SD is 3.530 even ignoring the mean. A reported 3.6 rounded to one decimal exceeds this bound. A separate weighted Cauchy inequality for nonnegative T−a initially suggested a minimum T no higher than 9.997. The limit relaxes to 10.64 after rounding. The data do not force T below 10 by that argument. There was no requirement for all controls to fall inside both reference intervals. [Bounds](results/reference_bounds.csv)

**Japanese fracture history.** In 20 with a prior fracture vs 89 without, ASI was 122.0 ± 67.5 vs 166.7 ± 128.3. The authors report P=.31. Welch gives .032 and the pooled-variance t test .134. For T, the corresponding P values are .06, .016 and .052. The paper allowed rank tests depending on normality. Keep the published analysis. Highlight the sensitivity to test choice in future plans for skewed data. Dropping any nine observations solely from the larger group still leaves its ASI mean at least 123.91. This follows because excluding k observations can lower the mean by at most SD × √[(n−1)k/{n(n−k)}]. We cannot recover ranks or future fracture risk. [Tail check](results/fracture.csv)

## Sources, confidence and use

* [Querin et al., JNNP, Methods and Table 2, pp. 811–812](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975824/#JNNP2015311305TB2). T in nmol/L and LH in IU/L. T 19.2 ± 7.1 vs 16.2 ± 4.4. LH 6.84 ± 3.6 vs 4.8 ± 3.6. Local age-matched controls. For calibration only we use case age 57.3 ± 10.2 in both Italian arms.
* [Kawase et al., Methods and Table 1, PDF p. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/) and [Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx). Same units. T 28.2 ± 14.2 vs 23.5 ± 11.9. LH 5.4 ± 3.1 vs 4.2 ± 2.8. Previous leuprorelin exposure excluded by design. The [B08c recombination](../../bone/tables/) supports the hormone summaries despite discrepancies elsewhere in the table. This check predated the present hypothesis. Both studies and supplementary table inspected directly. The Japanese arithmetic was exploratory.
* **H02a, H06a–b 6/10.** High confidence in conditional arithmetic. Moderate in its bearing on feedback because a higher joint mean can be biologically meaningful. **H02b–d 4/10** for analysts designing paired controls, high confidence as scenarios only. **H06c 3/10** for interpreting reference intervals. **H06d 4/10** for choosing sensitivity analyses, low confidence for prognosis. Potential **7/10** if paired repeated measurements and independent phenotypes show whether conditioning on T, binding proteins and time unmasks a reproducible difference in LH regulation. Compare timed, age-matched local groups with and without pairing. Report each component and its relationship to an external outcome before using the index to stratify a study.

From this directory run `python3 -B identity.py`, `python3 -B controls.py`, `python3 -B reweight.py` and `python3 -B sensitivity.py`. The last two take the same optional CDC data path as [H01](../). Keep its dependencies and the sibling T19 files. T, LH and ASI are denoted t, l and u in code. SDs are plug-in population targets in simulations unless stated. No recreation of individual clinical measurements.

**09:18 UTC update to H06c.** A stronger [joint inequality in H07d](../bounds/) rules out support confined to T≥10 even after allowing for rounding, conditional on all six control summaries describing the same 60 pairs. The weaker Cauchy bound above remains inconclusive.
