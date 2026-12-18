# T19c–e and T20 | The choice of control group can reverse the apparent hormone difference

**AI-assisted, preliminary · 18 December 2026 · Comparison of human group summaries, no matched patients or treatment inference.** [NIH source audit](README.md) · [Trial schedule](../T18/)

## T19c–e · Repeat the comparison against different population references

The 2009 NIH SBMA report compares **androstenedione of 100 ng/dL to 121**. Men in two more recent US survey periods averaged **74–75** after weighting to approximately the same age and body mass index (BMI). Restricting to fasting morning examinations gives **79–81**. The direction reverses. For total testosterone, the case mean of 621 ng/dL remains higher across the main reference choices.

| Reference, observed men with age and BMI reweighted | Total testosterone, ng/dL | Estradiol, pg/mL | Androstenedione, ng/dL |
|---|---:|---:|---:|
| NIH SBMA, published mean ± SE | 621 ± 35 | 60 ± 4 | 100 ± 9 |
| Historical reference printed at NIH | 520 ± 4 | 38 ± 1 | 121 ± 3 |
| 2013–16 NHANES, all sessions | 427.3 | 24.4 | — |
| 2013–16, morning and ≥8 h fast | 467.4 | 25.8 | — |
| 2017–March 2020, all | — | 25.6 | 74.1 |
| 2017–March 2020, morning and ≥8 h fast | — | 25.9 | 78.6 |
| August 2021–August 2023, all | 470.4 | 24.6 | 74.5 |
| August 2021–August 2023, morning and ≥8 h fast | 497.8 | 24.7 | 80.6 |

For the last survey, the 95% design intervals in the morning subset are **468.5–527.1**, **23.4–26.0** and **75.1–86.2**, respectively. Most uncertainties about the comparison lie outside these intervals. The years, geography, sample collection and assays differ. The original SBMA group has only 57 men, and the BMI information comes from 56. Calibration cannot remove unmeasured differences. Neither control series defines the unobserved counterfactual for those specific participants.

### Challenge the influence of high readings

* Dropping the five NIH values above the reported total testosterone limit and applying the same cutoff to each fasting morning survey group, keeping calibrated weights fixed, gives **minimum point gaps +87.8 and +67.8 ng/dL** for 2013–16 and 2021–23. The range is conditional on the NIH mean, SE, extremes, percentages and sample size. These are not lower confidence limits.
* Removing the three above-range androstenedione values and truncating the survey similarly leaves about +10 ng/dL at the lower arithmetic bound in both periods. Omitting just the NIH maximum without truncating the survey gives a +11.9 point gap for the last fasting comparison. The nominal 95% interval's lower endpoint is +0.44, contrary to the expectation that it would cross zero. This is sensitive to rounding and uses a conservative illustrative 15 degrees of freedom for the survey contribution. [Tail checks](tail_comparison.csv)
* After calibration, testosterone in the later sessions averaged **389.3** versus **467.4** in fasting mornings in 2013–16. The difference is −78.1, design interval −94.3 to −61.9. The corresponding gap shrinks to −58.0 (−94.4 to −21.6) in the latest survey. These are different people. [Session comparisons](session.csv)

**5/10 today.** High confidence in the sensitivity of the androstenedione sign to the reference, limited confidence about the size or cause of a biological difference. A reviewer can distinguish the stability of the testosterone point comparison from the much less portable androstenedione result. To estimate disease associations, use contemporaneous comparison sera on the same platform with matched collection timing and medication information. **Potential 7/10** if a harmonized independent comparison resolves whether the profile reflects receptor compensation or differences in binding, sampling and assay.

## T20 · Can session differences span the placebo dips?

The [Japanese trials](../T18/) have placebo troughs near the visits without scheduled inpatient testing. The size looks similar to a morning–later difference in US surveys. The arithmetic makes a full timing explanation demanding.

For each Japanese placebo series use the ages, heights and weights in [K105, PDF p. 37, Table 2.7.6.1-4](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=37) and [K106, PDF p. 25, Table 2.7.6.2-4](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=25). Both were checked in the Japanese dossier. Compare men ages 30–69 in 2011–16, with 2013–16 as sensitivity. The windows compare fasting mornings with all later sessions. Missing support is reported, including all failed weight checks.

| External calibration | Later relative reduction | Japanese dip vs neighboring mean | Required switch to later if neighbors all fasting mornings |
|---|---:|---:|---:|
| 06DB, age only | 17.0% | 21.7% and 19.7% | Both exceed 100% |
| 06DB, age and BMI, assumed SD 4.5 | 18.3% | Same | Both exceed 100% |
| 06DB, age, height and weight, US non-Hispanic Asian subset | 27.1% | Same | 80% and 73% |
| 11DB, age, height and weight | 16.4% | 15.1% | 92% |
| 11DB, age only | 16.6% | 15.1% | 91% |

The primary **06DB overall age, height and weight match failed the morning support rule**. The subgroup cannot substitute for Japan. With age alone, estimated afternoon-to-morning ratios were .85 and .86, evening-to-morning about .78 in both. In the 11DB height and weight match the later-to-morning ratio is .836, 95% interval .759–.914, with effective sample sizes of just 112 and 139. The point gap is sufficiently large under a *proportional* model. Using the external absolute ng/dL difference instead requires 126% of the group to switch. The choice of scale matters.

If r is the proportional reduction from morning to later, a switch from an all-morning group to fraction f later predicts a dip fr. Even allowing some later observations at the neighboring visits, a dip d requires a minimum change in fractions d(1−r)/[r(1−d)] when d ≤ r. The full mixture calculation [includes unsuccessful scenarios](mixture.csv). It does not propagate the precision of either the external contrast or the Japanese means into a probability of a switch. We have no evidence these shifts of appointment times occurred. Overnight fasting is entangled with session. Separate feeding, sleep and site effects remain unknown.

[Parikh et al., Table 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6280590/) found AM and PM testosterone medians of 524.4 and 329.3 in paired samples from 62 men and androstenedione medians of 83.0 and 48.5. That younger group supports timing sensitivity. The ratio of medians is not a median within-person ratio. [Glover et al.](https://doi.org/10.1007/s12020-026-04873-4) also examined recent NHANES testosterone trends, using different inclusion and modeling choices. It overlaps these survey periods.

**4/10**, high confidence in the mixture arithmetic and low confidence about transport or mechanisms. First recover collection time and meal status by site and visit before correcting any trial result. The more valuable study retains those details alongside paired changes in multiple hormones.

## Methods and forecasts

* [Rhodes et al., Tables 1, 3 and 4 with notes](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/). Examined men ages 37–79. The NIH targets were age 53 ± 10 and BMI 28 ± 5. Within each survey period, analyte and sampling window, entropy calibration tilts the survey weights to match both means and second moments. The calibration ignores uncertainty in those targets. [Alternatives](sensitivity.csv) include no tilt, age alone, different BMI assumptions, removing self-reported diabetes or cancer and different fasting rules.
* [Input manifest](manifest.csv) gives direct CDC URLs, codebooks and SHA-256 digests for 35 public files. Period codes G, H, I, P and L are 2011–12, 2013–14, 2015–16, 2017–March 2020 and August 2021–August 2023. P has no total testosterone in the inspected panel. The G through I cycles use examination weights. P uses WTTSTPP and L uses WTPH2YR. Concatenated two-year cycles are scaled jointly, so dividing every survey weight by the number of cycles gives identical estimates. No pooled series is an independent replication of its parts.
* [TST_H analytic notes](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/TST_H.htm) give a method change and a forward equation naming ng/mL. G is in ng/dL. Applying slope 1.021 and intercept .182 or 18.2 in ng/dL gives 2011–14 fasting morning means of 459.7 or 468.9. Raw values were also checked. T20 uses 18.2 for G. The table above avoids that conversion.
* FASTQX session code 0 indicates morning, 1 afternoon and 2 evening. Main fasting time is the shortest known interval since a meal or listed intake, with unanswered items excluded. Comparisons use survey strata and masked primary sampling units within cycle. Linearized errors include calibration, with recalibration after deleting each sampling unit as a check on primary means. For the last fasting testosterone mean the two SEs were 13.74 and 13.77. [Availability](missingness.csv) · [Estimates](survey.csv). A tiny nonzero value returned by one XPORT reader for numeric zero is reset to zero. T20 excludes raw groups under 100, effective sample size below 60, largest weight over 5%, or unstable calibration. [Estimated ratios](timing.csv) · [Failed checks](weak_support.csv)
* The initial T19c forecasts at 04:27–04:31 UTC were 395–470 total and 415–500 fasting morning testosterone, 10–18% lower later. After seeing G and H the analyst narrowed the relative gap to 14–21%. In held-out I the means were 436 and 473, with a 16.1% gap. The later L window exceeded the separate 385–470 and 410–495 predictions slightly, with only an 11.7% gap. The androstenedione forecast below 105 held. T20 at 04:34 predicted afternoon ratios .80–.90 and evening .75–.84 before disaggregation. The primary full calibration frequently lacked support. The age-only sensitivity fit. These are exploratory comparisons selected after studying the Japanese visit pattern.

## Reproduction

Python 3.10+, NumPy, pandas 2.2.3 and SciPy. Run from this folder. To use a local directory of CDC files, add `--source-dir PATH` to survey.py and the positional argument `PATH` to tails.py and timing.py. Otherwise the code checks public downloads in memory against the manifest. All output tables were regenerated from the 35 inputs and compared before publication.

```sh
python3 -B historical.py
python3 -B survey.py
python3 -B tails.py
python3 -B timing.py
```
