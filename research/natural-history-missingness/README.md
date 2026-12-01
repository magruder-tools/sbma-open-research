# Natural-history functional score missingness audit

SBMA Open Research · Exploratory secondary analysis · 1 December 2026

## CO-18 — Functional-score decline at 12 and 24 months is directionally robust to known endpoint missingness in one natural-history cohort; the 36-month contrast is less identified

**Status: exact aggregate arithmetic and conditional score-range bounds; no individual records or independent clinical replication.**

Blasi et al. (2023) followed 73 people with SBMA retrospectively and reported annual functional assessments at the baseline and at 12, 24 and 36 months. Their Table 1 gives the SBMA Functional Rating Scale (SBMAFRS) mean and number of measured people at each visit. The original 14-item instrument has integer totals from 0 to 56, with higher scores representing better function. This permits a deliberately weak-assumption check of the effect of unobserved scores on the mean point change, without reconstructing or imputing a single individual's value.

### Source extraction and score totals

| Visit | Measured n / initial 73 | Printed mean | Compatible integer sum |
|---|---:|---:|---:|
| Baseline | 73/73 | 46.23 | 3375 |
| 12 months | 70/73 | 45.23 | 3166 |
| 24 months | 73/73 | 43.41 | 3169 |
| 36 months | 48/73 | 42.15 | 2023 |

Each displayed mean to two decimal places has exactly one integer total consistent with rounding to the given precision, even including both endpoints of each rounding interval. This is conditional on ordinary unweighted means of non-prorated integer total scores. The denominator is the original 73-person cohort, not a population prevalence sample.

### Two different estimands

1. **Hypothetical full-cohort mean change**: fill the unobserved follow-up total only as an unknown number bounded by 0 and 56 times the number unobserved. All baseline measurements are reported, making the original cohort's baseline sum available.
2. **Mean paired change among measured follow-up participants**: all these participants would have baseline measurements, assuming the reported study cohort is fixed, but the sum of their *particular* baseline values is not published. Its bounds use the total baseline score and the largest/smallest possible nonmeasured-subset baseline sums.

Let the cohort size be N = 73, the baseline score sum be B = 3375, the measured follow-up size be n, the number unobserved be m = N − n, and the measured follow-up sum be S. The full-cohort difference of means lies between (S − B)/N and (S + 56m − B)/N. The baseline sum for the observed follow-up subset lies between max(0, B − 56m) and min(56n, B). Subtract these from S in reverse order and divide by n to bound the measured subset's paired change.

These use only the counts, means and theoretical instrument range. Any additional distributional information or documented missingness mechanism can narrow the intervals; the reported IQRs are not imposed because their exact calculation convention and subgroup distributions are not specified.

| Follow-up | Unmeasured scores | Full-cohort mean change, bounded | Measured-subset mean paired change, bounded | Average unobserved endpoint score required to erase full-cohort decline |
|---|---:|---:|---:|---:|
| 12 months | 3 | −2.863 to −0.562 | −2.986 to −0.586 | 69.67 (outside 0–56) |
| 24 months | 0 | −2.822 | −2.822 | Not applicable |
| 36 months | 25 | −18.521 to +0.658 | −13.854 to +1.000 | 54.08 (inside 0–56) |

### Interpretation and limits

- At 12 months, even three unobserved **56/56** scores could not reverse the negative full-cohort mean difference. The measured-subset paired direction is also negative throughout its relaxed bounds.
- At 24 months, the printed denominators show full score coverage. The compatible group score sum is 206 points lower than at baseline, giving a mean difference of −2.822 points, or −1.411 points/year by simple division. It is a useful descriptive anchor from the complete nominal cohort, not a confidence interval, individual progression estimate or separate independent model. The paper's all-visits generalized estimating equation (GEE) result was −1.41 points/year (95% CI −2.07 to −0.75); these similar values are based on the same cohort and do not constitute replication or re-estimation of the GEE.
- At 36 months, the full-cohort point direction is not guaranteed solely by the observed scores. The 25 hypothetical unobserved endpoint totals would have to sum to at least 1352, or average **54.08 out of 56**, to erase the full-cohort mean decline relative to baseline. Their actual scores are unknown; being near the theoretical maximum does not establish the probability or plausibility of that scenario.
- The 48-person measured-subset mean paired change is a distinct quantity. Because their baseline sum is not separately given, the available mean difference of 42.15 − 46.23 = −4.08 compares differently sized sets. The relaxed range-only bound can include zero. A published baseline summary for those particular 48 would directly identify their paired mean change.

The source attributes most late missing data to patients changing referral centers and describes the authors' confidence that attrition was unrelated to disease course. The arithmetic here does not show that the explanation is false, nor test a missingness mechanism. Full-cohort hypothetical scores require all 73 to have clinically defined outcomes at each assessment; a death, ineligibility, or other structurally undefined outcome would instead require a different estimand. The mathematical thresholds are neither imputations nor clinical decision thresholds. No individual data, confidence bounds, causal or treatment claim, or recommended clinical action is supplied. Full-case pairing and arithmetic are conditional on the printed counts, ordinary scoring and a fixed nominal cohort. No claim of generalizability beyond this selected retrospective cohort is made.

This extends prior project work on Blasi endpoint availability and longitudinal GEE results with a new exact range-bounded missingness sensitivity and paired-change identifiability distinction for SBMAFRS. It is separate from prior PRISM, PIONEER, functional-composite, walking-threshold and BVS857 work.

### Reproduction

Run `python3 analysis.py` in this directory. The dependency-free script reads `inputs.csv`, enumerates every compatible integer score sum, produces `results.csv`, and independently checks the interval endpoints against exhaustive enumeration of possible **aggregate sums** only. All interval arithmetic uses exact rational numbers before output rounding. No participant records, synthetic individual scores or source PDF redistribution.

Sources: [Blasi et al., Scientific Reports 2023, DOI 10.1038/s41598-023-44419-6, Table 1, longitudinal analysis and Discussion](https://doi.org/10.1038/s41598-023-44419-6); [publisher PDF, Table 1 on printed page 3](https://www.nature.com/articles/s41598-023-44419-6.pdf#page=3); [Hashizume et al. 2015, original SBMAFRS, Section 3.1/Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/).
