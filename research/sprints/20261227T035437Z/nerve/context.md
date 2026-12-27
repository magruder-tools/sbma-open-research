# Why published studies can sound different

**27 December 2026 · Exploratory comparison.** [Reconstruction of Ni et al.](README.md) · [Rank analysis](age_scale.py) · [Results](results/age_scale.csv)

## Separate the variables in the question

- [Suzuki et al., Brain, 2008](https://doi.org/10.1093/brain/awm289), abstract. Shorter repeats (<47) were associated with lower sensory amplitudes. The investigators also reported a trend in postmortem observations, a different line of evidence. They did not use the same split as Ni et al.
- [Kim et al., Muscle & Nerve, 2018](https://doi.org/10.1002/mus.25977), abstract. In 62 patients, multiple regression including examination age and duration found a negative motor association with repeat count, with no significant sensory association reported. The exact covariates, measurements and uncertainty for each nerve require full-text confirmation.
- [Rhodes et al., Brain, 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/) Tables 5 and 7 and [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC2792370.1/awp258_SBMA_tables_revisedpc.doc). The right-sided average sensory response had a Spearman correlation of +.28 with repeat length and −.67 with age. Only age was significant for average SNAP in their selected regression. Variable selection and the absence of a significant result do not establish a zero effect.

**How much age imbalance could explain the two marginal correlations?** If measured on the same complete observations, the numerator of a partial rank correlation controlling for age is r(response, repeat) − r(response, age) × r(repeat, age). It vanishes in Rhodes' example at a repeat-age correlation of −.418, roughly −.429 to −.407 allowing rounding. This is a threshold. The actual joint correlation for their precise nerve subset is unknown here.

For comparison, in the Ni data the correlation of repeats with diagnosis age is −.462 on 79 complete triples. The correlation with the three-nerve mean is +.431 and the age-adjusted rank correlation is +.247. Controlling both age and duration gives +.228. Ni has three sensory nerves and Rhodes also tested the radial nerve. Age at diagnosis can precede or follow electrophysiology. Do not substitute one cohort's age relationship into the other as a measurement.

## Can ordinary age differences account for the sural result?

[Taams et al., Neurology, 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10558170/), Methods and [Table 3](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/0b14/10558170/724f95b777b7/WNL-2023-000461t3.jpg). In 1,372 men in the population without chronic polyneuropathy the first four decade medians from age 40 are 11.2, 9.4, 8.2 and 6.4 µV. For men with skin temperature at least 30 °C the corresponding values are 11.8, 9.1, 7.8 and 6.2. These are medians. They cannot define a mean SBMA age slope.

We asked what would happen **if** the difference between these medians applied additively or proportionally to the measured amplitudes. Include the 70 men with a sural measure and diagnosis age in the four decades covered, 15 with >49 repeats. Keep duration in every comparison. Subtract each decade median and add back the forties median, or multiply each value by the forties median divided by its decade median.

| Assumption | Gap >49 versus ≤49 in µV | Conditional 95% interval |
|---|---:|---:|
| Same subset without external age pattern | +3.27 | −0.06 to +6.59 |
| Additive age differences | +1.97 | −1.43 to +5.38 |
| Proportional age differences | +2.92 | −0.84 to +6.67 |
| Additive using warmer subgroup | +1.53 | −1.95 to +5.00 |
| Proportional using warmer subgroup | +2.80 | −1.20 to +6.81 |

Restricting to ages 40–59 also leaves positive but imprecise differences. HC3 intervals condition on each external curve as fixed. [Recompute](sural_reference.py) · [All comparisons](results/sural_reference.csv).

**Interpretation.** The external pattern can reduce the observed difference, especially on an additive scale. The referral setting, countries, test methods, age proxy, temperature, participant selection and disease all limit transfer. Taams used a bilateral 14 cm protocol with a 4 µV abnormality threshold. Ni reports the right nerve and a 6 µV reference. Neither the clinical reference nor the external age curve is established as the correct standard for SBMA.

**A useful direct test** would retain age on the day of testing, duration since first weakness, height, skin temperature, side and whether the response was absent or untested. Estimate repeat effects continuously in a second cohort with common age support, keep nerve-specific estimates, and compare prediction errors with and without repeat count. Repeated measures are needed to separate cross-sectional differences from sensory decline.
