# Could urinary creatinine explain the titin result?

**U01a–d and U04 · AI-assisted, preliminary · 18 December 2026 UTC.** [Original source audit](README.md) · [Calculation](denominator.py) · [Independent arithmetic](verify_bounds.py)

**Ask for a small aggregate check before requesting individual data.** For each group on the *same complete specimens*, report the geometric means of urinary titin/creatinine and creatinine/osmolality. Their product gives the geometric mean of titin/osmolality in compatible units. The multiplication works even if the two recorded ratios are strongly related. Include the number tested, missing or below quantification, and the log standard deviation of the product for uncertainty. Reporting raw titin, creatinine and osmolality geometric means directly would be simpler still.

In a Japanese funding report, urinary titin divided by creatinine is substantially higher in spinal and bulbar muscular atrophy (SBMA) than in amyotrophic lateral sclerosis (ALS). Low creatinine in SBMA could increase the ratio. **The public figure constrains how far the denominator explanation can go under explicit conditions, but the actual denominator data are missing.** A large group difference can coexist with poor performance at a fixed decision threshold.

## U01a · What did the assay measure?

**03:48 forecast, evidence through 04:27 UTC.** I expected a creatinine-only explanation to require a larger shift than evidence on creatinine generation would suggest. That prediction remains unresolved. The paper on [serum creatinine at similar measured lean mass](https://pmc.ncbi.nlm.nih.gov/articles/PMC4931718/#acn3324-fig-0001) and the [M07 analysis](../muscle/M07.md) make a disease-related difference plausible. Neither gives the required spot urine distributions.

- [Yamada, KAKEN report, pp. 1, 3–4](https://kaken.nii.ac.jp/ja/file/KAKENHI-PROJECT-21K15693/21K15693seika.pdf#page=4). The English summary indicates creatinine normalization. Figure 2 shows the four groups. Figure 3 gives an area of 0.976 for SBMA versus ALS. Its sample sizes, the box conventions and the relationship between the groups plotted are not explicit. [P42–45](README.md) details the evidence for 69 SBMA against a possible 50 of 70 ALS cases.
- [Original assay study, Tables 4–5 and notes](https://pmc.ncbi.nlm.nih.gov/articles/PMC5171804/). The table headings use the same unusual units. The authors define the ratio as titin in nmol/L divided by creatinine in mg/dL, multiplied by 100. This yields pmol/mg. Confirm the actual assay and formula before converting other studies. Their data in healthy volunteers also show variation with collection time.
- In this analysis let **R = T/C** after unit conversion. T and C are concentrations of the urinary N-terminal titin fragment and creatinine. Let D = C for a question about raw concentration, D = C/osmolality for an alternative dilution correction, or D = C × flow for a rate measured over a corresponding timed collection. The outcome of interest is R × D. The third interpretation needs a timed collection. None directly measures muscle production or tissue damage.

**Why the ROC alone is insufficient.** For any positive ratio distribution one could set C equal to a constant divided by R, giving identical T everywhere. Equally, a common constant C preserves the full ordering of R. Both explanations reproduce the plotted ratio exactly. Two such mathematical examples make no claim about real concentrations. Even the published SBMA and ALS numerical summaries cannot safely be divided and called an estimate of raw titin.

## U01b · When does the median survive?

**Forecast after reading the boxes 04:03, result 04:20 UTC.** If the boxes give quartiles, the plotted lower SBMA edge is much higher than the upper ALS edge. Allow the two original axis calibrations to work against the contrast and move each feature an additional three pixels in the adverse direction at 330 dpi. This gives a lower SBMA quartile with a floor near 109.36 and an upper ALS quartile of at most about 53.18. The plotted minimum in SBMA also has an upper bound near 53.18 under this reading. [Calibration range](results/envelopes.csv)

Suppose all except 17 of 69 SBMA observations have D ≥ d, where d is any positive number. Suppose all except the number in the last column have ALS D ≤ 2d. The median of R × D in SBMA must exceed that in ALS **in these samples**. No assumption about the association of R with D is needed.

| ALS group used for comparison | Guaranteed at or below about 53.18 | Maximum exceptions above 2d |
|---|---:|---:|
| Figure 2 contains 70, use all 70 | 52 | 16 |
| Figure 2 contains 50, use all 50 | 37 | 11 |
| Figure 2 contains 70, choose any 50 | 32 | 6 |
| Same 69 SBMA and the 50 in the hypothesized empirical ROC | 38 | 12 |

At least 52 SBMA ratios meet the lower limit across [nine standard quantile definitions](results/order_indices.csv). Even if all 17 low-D observations fall in that set, 35 still meet both requirements. In the first ALS scenario, 52 − 16 = 36 meet both requirements. Each count exceeds half the corresponding group. The last scenario uses a different constraint. The last horizontal run of [Figure 3](results/area.csv) puts 38 ALS scores below the lowest SBMA score, assuming the identified orientation, common scale and cases, no ties and one observation per person. This version uses the SBMA lower quartile and an upper limit for its minimum. It does not need the ALS upper quartile.

**The twofold forecast only narrowly passed.** With these margins the multiplier could be up to, but less than, 2.0565 approximately. At four pixels this drops to 1.984. At ten pixels it is 1.612. Three pixels is a sensitivity scenario chosen after seeing the figure. It has no statistical coverage interpretation. The median claim fails without a suitable percentile interpretation of the boxes, measured bounds on D or the required overlap. [All scenarios](results/median_conditions.csv)

The same assumptions can give much weaker bounds on the probability of correctly ordering a pair. At three pixels with a maximum multiplier of two and **no** exceptions, the elementary box-based lower bound is 2,993/4,830 = 0.620 in the full 70 comparison. Allow six and seven adverse exceptions in SBMA and ALS and the bound falls to 0.464. A bound below one half is inconclusive. It does not exhibit a reversal. For the calculation, count only bin pairs whose worst endpoints still imply a strict win. Remove highest SBMA and lowest ALS bounds first for the exceptions. [Pairwise bounds](results/area_floors.csv)

## U01c · The geometric mean offers a different test

**Prediction after seeing the figures 04:13, results 04:20 and check 04:27 UTC.** For positive values in the same samples, the geometric mean (GM) of R × D equals GM(R) × GM(D). Thus a conservative lower bound B on GM(R) in SBMA divided by GM(R) in ALS has a direct interpretation. To bring the geometric means of R × D to equality or reverse their order, **the ALS geometric mean of D must be at least B times the SBMA value**. The table reports approximate bounds. These are deterministic sensitivities to evidence and assumptions, without sampling intervals.

| Comparison | Quartiles and plotted extremes | Add 27.2 as ALS arithmetic mean | Instead use SBMA mean, SD and minimum plus ALS mean |
|---|---:|---:|---:|
| All 70 ALS | 2.701 | 4.304 | 5.329 |
| Figure 2 contains 50 ALS, no link to the 70 assumed | 2.691 | — | — |
| Any 50 of 70 | 1.973 | 3.074 | 3.807 |
| 50 of 70 constrained by the ROC | 2.200 | 3.074 | 3.807 |

The forecast that the figure alone could guarantee a twofold lower bound missed for an unrestricted subset. With five additional pixels the 1.973 bound drops to 1.821. **Do not use the larger numbers without checking the summaries.** The [JNNP abstract](https://jnnp.bmj.com/content/92/10/1072) gives 27.2 for 70 ALS observations without establishing all of these assumptions. The SBMA 190.7 ± 100.5 in [Sipos et al., §2.8.5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12524967/) is secondary. If these are medians, transformed results, different specimens or other dispersion measures, the corresponding scenarios do not apply. If zeros, omitted low values, censoring or substitution affect the lower tail, even a plotted minimum can be misleading. No geometric mean of a strictly positive distribution should be inferred in that situation without quantification rules.

### How to check the table

1. Allow the same three extra pixels. Assume the lower SBMA whisker gives the actual minimum and no ALS value exceeds the highest symbol. The worst SBMA bins have frequencies 17, 17, 18 and 17 with lower bounds approximately 40.12, 109.36, 175.36 and 240.07. For 70 ALS the upper bins have frequencies 17, 18, 17 and 18 with bounds 18.88, 26.00, 53.18 and 131.48. Use full precision in the script. Weighted log averages and exponentiation give a floor of 117.27 and a ceiling of 43.42. Removing the lowest 20 ALS bounds allows the largest subset mean. The ROC link can tighten the upper bound for a further six observations.
2. For a rounded ALS arithmetic mean of 27.2, the geometric mean cannot exceed 27.25. For any 50 selected out of 70 the corresponding ceiling is 70 × 27.25 / 50 = 38.15 by nonnegativity.
3. A second SBMA calculation needs the displayed minimum, a mean and SD, with no quartile assumptions. Let l be the lower limit, m = 190.65, v = 100.55², b = m + v/(m−l). A quadratic through log(l) and tangent to log at b lies below log for x ≥ l. The interpolation error has sign (x−l)(x−b)² because the third derivative of log is positive. Write that quadratic as log(b) + (x−b)/b + a(x−b)² with a negative. Its mean is at least log(b) + (m−b)/b + a[v+(m−b)²] since the actual mean is between m and 190.75, below b, and the population-normalized variance is at most v. This also covers a rounded sample SD. Equivalently, take the log mean with weight v/[(m−l)²+v] on l and the rest on b, then exponentiate. This gives an SBMA floor of about 145.22. The two arithmetic routes agree. [Detailed bounds](results/geometric.csv)

These are conservative comparisons, not necessarily the sharpest possible joint bounds. Missing covariance does matter for conventional uncertainty on log outcomes. Request the variance of the log product or the covariance of the two log components and the unique number of people, preferably with a participant-level uncertainty analysis if observations repeat.

## U01d and U04 · An empirical warning and an unsuccessful check

**03:51–03:58 UTC, source recheck 04:24.** In a separate UK ALS study of another analyte, [urinary p75 extracellular domain](https://pmc.ncbi.nlm.nih.gov/articles/PMC12374632/), see Methods on normalization, Table 1, Figure 2 and the longitudinal paragraph before the survival analysis. With 24 returning participants, first versus second visit P was 0.218 for the raw concentration, 0.011 with creatinine normalization and 0.332 using osmolality. Point summaries rose under all three choices. Comparing the three P values does not test whether the effects differ. Intervals between visits varied from two to 13 months. Four high and 14 low creatinine observations were excluded during sample selection. The text pairs a negative creatinine–osmolality rank correlation with a positive interval. Verify the direction and the printed units before quantitative reuse. This study motivates a prespecified sensitivity check. It cannot calibrate the Japanese SBMA comparison.

For U04 the forecast was a smaller contrast for urinary p75 than for titin if muscle damage contributes. Dividing one ratio by the other on the same specimens could cancel the shared creatinine factor, although p75 may itself respond to neurological disease. The Yamada JNNP abstract refers to p75, but I could not verify any corresponding SBMA result. Neither the accessible abstracts and subsequent citations nor searches of article and data indexes including Crossref, OpenAlex, DataCite and Figshare returned a verified paired SBMA comparison. Full journal access failed. The forecast remains untested.

**Impact and confidence.** U01a 4/10 for defining the quantity to measure, U01b 4/10 given its calibration sensitivity, U01c 5/10 for identifying a practical aggregate check, U01d 3/10 for an adjacent caution. U04 2/10 until specimen overlap can be established. High confidence in the conditional mathematics, moderate in the graphical inputs under the quartile convention, low in any inference about unmeasured creatinine or biological mechanism. Potential 7/10 for U01 or U04 only if a direct, independently checked comparison under alternative normalization adds information beyond routine measures in the relevant clinical population. A new cohort should retain dilution, kidney, activity, muscle and collection-time measures, include disease mimics and evaluate performance at fixed thresholds.

## Replay

Follow the [P42–45 instructions](README.md#reproduce-the-calculations) first, keeping the derived tables in the default `results` folder. Run the following with assertions enabled. The second command uses the standard library, separate fixed frequency bounds, decimal arithmetic and an independent quadratic calculation.

    python denominator.py 21K15693seika.pdf
    python verify_bounds.py

The plots were inspected directly. The computation uses only public group summaries. No individual-level data, recreated points, paper figures or text are redistributed. Source filters and file hashes for P42–45 apply here as well.
