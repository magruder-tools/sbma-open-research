# W14a–i and W14k | Checks on scoring and interpretation

AI-assisted, preliminary · 18 December 2026 UTC · [Main finding](README.md) · [Percentage changes](percent.md)

## Score definitions

The trial used QualityMetric scoring code with SAS. We did not inspect that proprietary code or reproduce questionnaire items. As a sensitivity calculation, use 50 plus a weighted sum of each norm-based domain's deviation from 50. The eight coefficients for each conventional score are the public **version 1** equations [(1)–(4)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6444470/). They match, to stated precision, the conventional US columns in [Maglinte et al., Table 6, SF-36v2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3582698/#T6), which also gives the two alternative oblique columns and a second orthogonal column. Applied to their [US Table 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC3582698/#T4), the conventional equations give 49.214 and 53.784 versus the printed 49.22 and 53.78. The denominators in that US table vary slightly. This is a check on implementation and approximate transfer, not verification of the trial scoring program.

In [Rhodes, Table 6](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/#T6) the raw general-health row includes 3 against a labeled minimum of 5. We used the normed group columns only. The reference means cover a broad age range and the comparisons permit no prevalence estimate. Even four hypothetically missing men with unusually high scores could not readily close the four-domain gap. With favorable rounding they would need to average 107 on these normed domains if all 53 observed men contributed to each. This is an arithmetic illustration. Respondent-level completeness and the national age weights need checking.

## What could be deduced before the supplement?

* **W14a–b, 04:28 UTC.** The pre-calculation expectation was an adverse MCS contrast more than 0.55 times the favorable PCS difference. Table 4 gives 6.5 versus 5.7. Placebo physical functioning and physical role did decline on available means. Stability of the mental-health domain was a possibility. Its unmatched difference of changes is −3.3 and its paired bounds admit zero.
* **W14c–e, 04:30–04:32.** The estimates of the recruitment cohort's two summaries were both within 0.5 points of the printed SBMA values. The anticipated +7 contribution from physical scores is close. The anticipated −5 from the rest was too small in magnitude (−6.67). Both predicted changes of sign under oblique scoring held. The conventional net difference alone is sensitive to rounding.
* **W14d.** Write P and M for the two changes. Both M + 0.542404 P and P + 0.454… M have nonnegative domain coefficients when using the exact ratios in [projection.py](projection.py). Their observed contrasts have opposite signs. If all domain changes shared one direction between arms, this could not happen. With only the first four domains moving and arbitrary directions, a linear program requires at least one contrast of 26.93 points in magnitude. Fixing only emotional role and mental health admits a maximum as small as 6.92. Thus the summaries alone do not identify a particular affected domain. [Results](results/offsets.csv).
* On the rounded point changes, M + 0.542404 P has contrast −3.408. A Welch sensitivity calculation gives nominal P=.068 even with perfect negative correlation in both arms. P − M has contrast +12.2 and nominal P=.024 under that assumption. The latter emphasizes the split by construction. These exploratory projections, [shown at six assumed correlations](results/projections.csv), have no multiplicity adjustment or clinical threshold. **4/10** for preventing an over-specific attribution. High algebraic confidence, conditional on linear scoring of the same people.
* **W14h, 04:35, revisited at 08:36.** An initial idea used assumed normative score ranges to bound variability. The actual SDs in the appendix permit a stronger check. Take Z = M + 0.351064 P, with the exact ratio cancelling the physical-role contribution. In each arm, the triangle inequality on centered responses gives SD(Z) ≥ SD(M) − 0.351064 SD(P). For any n paired observations selected from N at a visit, the subset SD cannot exceed the full SD times √((N−1)/(n−1)). Add such maxima at both visits for each domain, multiply by the absolute weight in Z, then add over the first four. Allow ±.055 on SDs.

| Arm | Required SD of Z, at least | First four domains can supply at most | Remaining weighted SD, at least |
|---|---:|---:|---:|
| Placebo, 22 pairs | 6.277 | 3.950 | 2.327 |
| Active, 21 pairs | 7.984 | 4.128 | 3.856 |

Even allowing each conventional weight to vary by .01 leaves lower bounds of 1.01 and 2.51. At .02 the placebo check becomes inconclusive. If the domains and components use different people or imputation, the argument can fail. **4/10**, high conditional confidence. This concerns variation within each arm. It does not estimate an effect. [Full sensitivity](results/variability.csv).

## Context checks that limit transfer

* **W14f, 04:32–04:34.** After predicting separately reported social or emotional concerns, we checked [PRISM-SBMA, Tables 3 and 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC11318780/). Emotional issues were endorsed by 74.3% of respondents older than the sample mean age and 85.5% of those at or below it. Decreased satisfaction in social situations was reported by 81.5% of independent walkers and 91.2% of those using assistive devices. This self-selected survey of 232 respondents used broad themes. These are neither diagnostic categories nor a validation of any SF-36 contrast. Overlap with trial volunteers is unknown. **4/10** for choosing what to ask, moderate confidence about generalizability.
* **W14g, 04:33–04:35.** In [BVS857, Table 1, cohort 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6415539/#T1), baseline summary means are 41 and 40 physical and 56 and 55 mental. No full profile there to test the prediction about its domains. In [the exercise trial, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4531056/#tbl2), intervention minus control changes are −0.6 physical and −2.6 mental. Both are small and in the same direction. This refutes any automatic expectation that changes oppose each other.
* [MEXPRESS, Supplemental Table 3, pp. 8–9](https://pmc.ncbi.nlm.nih.gov/articles/PMC9639628/) reports mixed-model effects of +2.91, +0.71 and −1.83 for physical, mental and role/social components. Applying the US two-component formula mechanically to the eight domain estimates gives +3.92 and −2.05. That failed test is a warning about different component systems, countries, scales and model fits. **4/10** for avoiding an invalid cross-trial conversion. High confidence in the mismatch, uncertain which factor explains it.
* [AMAT correlation report, Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4026974/#tab3) gives 0.82 for physical and 0.13 for mental. Shared NIH recruitment and scoring limit independent interpretation. The conventional components were designed to be orthogonal in a reference population. Their changes need not be uncorrelated in SBMA.

## Paired bounds and rerun

**W14i at 08:18 and W14k at 08:30** followed inspection of the supplement. The directional expectations were attenuation under alternative scores, a remaining adverse role/social contrast, and selective robustness for emotional role. These are post hoc checks of one trial. [bounds.py](bounds.py) uses five means per domain in each arm. The full baseline, those with baseline summaries and those retained are nested. So are the follow-up series and retained respondents. Every complement has to fit the printed range. Centered sums of squares impose further outer limits. The optional conventional scenarios add the published means for baseline summaries and changes, then widen these by half a point in a stress test. Necessary restrictions only. We do not assert that every endpoint is jointly attainable. The 12-month pair counts in the code are scenarios. Check the counts for the analysis population before reuse.

With Python 3.10+, NumPy, SciPy, requests and PyMuPDF installed, run these commands from this directory. The last four accept an optional path to the [Webappendix](https://www.ebi.ac.uk/biostudies/files/S-EPMC3056353/NIHMS267238-supplement-01.pdf). Keep the sibling [visits](../visits/) folder for the checksum-verified loader.

```sh
python3 -B mental.py
python3 -B study.py
python3 -B bounds.py
python3 -B projection.py
python3 -B figure.py
```

[Baseline results](mental-results.txt) · [Trial estimates](results/visit.csv) · [Role tests](results/role.csv) · [Change bounds](results/bounds.csv)
