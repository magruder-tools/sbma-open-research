# W14j | A percentage is ambiguous on a normed score

AI-assisted, preliminary · 18 December 2026, 08:30–08:33 UTC · [Main comparison](README.md) · [Rerun](checks.md)

**Do not enter the registry's four 24-month numbers as percentages in a pooled analysis.** All four means and SDs match the paper's point changes. A third set of numbers appears in the supplemental figure. The paper explicitly distinguishes an absolute calculation from a percentage analysis.

| Summary and arm | Table 4 points, also registry “percent change” | Group ratio in Table 4 | Approximate Figure S1 percentage |
|---|---:|---:|---:|
| Physical, placebo | −3.6 ± 8.4 | −10.3% | −9.09% |
| Physical, active | +2.1 ± 6.1 | +6.3% | +11.93% |
| Mental, placebo | +3.3 ± 9.3 | +6.5% | +8.92% |
| Mental, active | −3.2 ± 10.2 | −6.2% | −7.09% |

* [Paper Table 4 and footnotes](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#T4), Results on quality of life, statistical methods. The table's group percentage divides mean change by mean baseline, which can involve different denominators. The text gives P=.004 for the physical percent comparison and .01 for point changes.
* [ClinicalTrials.gov NCT00303446, outcomes 13–14](https://clinicaltrials.gov/study/NCT00303446?tab=results), [API](https://clinicaltrials.gov/api/v2/studies/NCT00303446). The two units say percent change. The registry gives 23 and 21 participants overall for each, whereas the paper gives 22 and 21 for the 24-month changes. The physical analysis describes a GEE including both visits (P=.014), and the mental analysis describes an interaction followed by a 24-month two-sample t test (P=.033).
* [Supplemental Figure 1 A–B, PDF p. 24](https://www.ebi.ac.uk/biostudies/files/S-EPMC3056353/NIHMS267238-supplement-01.pdf), caption says paired t test, .01 and .03, with SE bars. A simple comparison of independent randomized arms calls for separate groups. The observations over time are paired within people. The caption alone does not identify the analysis.

[figure.py](figure.py) uses the two embedded graphs with separate 13-tick calibrations. The midpoint of each bar and the center of the marker at 24 months agree within 0.12 percentage points. They differ by up to 0.62 at 12 months. A Welch check using approximate percentage means and SEs at 24 months gives P=.00492 physical and .0300 mental. Using point changes gives .01473 and .03512. These are internal checks, without the longitudinal models or full precision. Identical apparent SEs in both arms at 24 months could reflect pooled bars or graphic rounding. [Graph estimates](results/chart.csv) · [Approximate tests](results/tests.csv)

## A test of the individual percentage explanation

Suppose each graph point averages individual fractional changes R (expressed as percentages), each based on the same n paired observations as the mean point change D. Write B for baseline. Since Dᵢ = Bᵢ Rᵢ, their sample covariance satisfies

    cov(B,R) = n/(n−1) × [mean(D) − mean(B) mean(R)].

For the active arm at 24 months, 21 pairs start within a group of 24 with mean 34.0 and SD 12.8. Even allowing ±.055 in table entries, the paired mean cannot be below 29.188. With a half percentage point of graph error the lowest implied mean fraction is .11425. Their product exceeds the maximum mean point change of 2.155. **A negative covariance is necessary under this interpretation**, without using the graph SE.

To bound correlation let x be the paired mean minus full baseline mean b, T = (N−1) times the full baseline variance and H = Nn/(N−n). The paired baseline sum of squared deviations is at most T − Hx², since differences between retained and omitted means consume variance. Substitute this upper limit in the correlation denominator and minimize the absolute value over x. [Code](figure.py) checks the closed form by a scalar optimizer.

If the plotted bars are arm-specific SEs, the baseline and fractional change correlation must be **at most −.494** allowing half a percentage point of error in both the graph mean and SE, or **−.406** allowing a full point. These are necessary bounds under the stated inputs. They cannot establish that this averaging method was used. They do not imply that lower starting function predicts a treatment response. Baseline appears twice in an individual percentage, and a normed scale's zero is arbitrary. [Sensitivity results](results/association.csv)

**5/10 today for meta-analysis.** High confidence in the unit mismatch, moderate in the digitization, low in attribution of the discrepancy to any one formula. Recover the two estimands, denominators and software outputs. Prefer point differences and baseline adjustment to percent changes on a norm-based scale.

[W14l · Test of whether the absolute change must also correlate with baseline](absolute.md)
