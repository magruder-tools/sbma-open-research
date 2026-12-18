# One shared source of variation can change the apparent strength of the signal

**G11f · 18 December 2026, 08:12–08:17 UTC · AI-assisted simulation.** This sensitivity analysis uses only published group summaries from [Cooper-Knock et al. v1, S1 and S7](https://assets-eu.researchsquare.com/files/rs-11478873/v1/86e14272f521337ea2ca7ec3.xlsx). [Design and denominators](README.md) · [Equal group sizes and recording opportunities](burden.md)

**In random groups with no simulated AR effect, 3.9–10.3% reached at least 84 qualifying codes.** An artificial model treating the code indicators as independent gave 0.0223%. Allowing some people to have more recorded diagnoses across many conditions creates correlated threshold crossings. The published margins alone do not tell us which dependence model describes the real cohort.

These probabilities come from synthetic groups. They are neither the original paper’s p-values nor estimates of the probability that AR expansion has a clinical effect. We had already seen the apparent excess. Before simulation we predicted that varying recording density would raise the frequency of ≥84 codes substantially and might take it above 5%.

## Three models matching the same reported summaries

S1 reports 6,820,168 participant–code pairs in 489,727 people, giving a mean of 13.926 distinct diagnoses. There were 53,735 with none. The quartiles were **3, 9, 19** overall and **5, 10, 21** among those with any. Each model matches those seven distribution features and the mean. Standard deviations below are implied by the fitted models.

| Dispersion scenario | SD of number of codes | ≥84 codes passing the five-case gate | ≥663 retained person–code pairs |
|---|---:|---:|---:|
| Lower | 13.72 | 3.91% | 4.94% |
| Central | 16.53 | 6.61% | 7.59% |
| Higher | 20.80 | 10.32% | 11.01% |

Each row uses 100,000 groups of 106. For the central model the 95% Monte Carlo interval for the first probability is **6.46–6.77%**. That narrow interval measures simulation noise only. The models have the same marginal diagnosis probabilities. The central model gives means of 65.10 qualifying codes and 512.45 retained pairs, close to the earlier finite-population calculations of 65.07 and 512.31.

## An additional check on less frequent diagnoses

Condition on 398–410 pairs for the 44 common codes, the observed range allowing for unreported cells. This selected 7,805–8,226 simulations per model. Among these groups, **6.5–13.1%** had at least the observed 265 retained pairs for the less frequent diagnoses. Looking only outside chapters R and Z gives **25.3–32.8%** reaching the corresponding 135 pairs. For R and Z alone, **3.2–6.4%** reached 130 pairs. The chapter split followed the initial analysis and was chosen before these simulations. These correlated comparisons have no adjustment for multiple testing.

**Decision and confidence.** Impact 5/10 for investigators designing a phenotype screen. Randomize carrier labels within matched strata while keeping each participant’s diagnoses together, and repeat the eligibility rule in every draw. The preprint already used label permutation for a DMPK cancer question (Methods p. 5). That result cannot calibrate the AR analysis. High confidence in the simulated counterexamples, low confidence in applying any of their frequencies to the real population. Potential 7/10 with genotype checks and a reserved set of clinical hypotheses tested in a separate cohort.

## Model and checks

1. Use the 4,225 code proportions from S7, dividing the reported cases by 484,561. Allocate the difference from the target mean evenly to the other 8,037 possible codes for calibration only. Transporting distribution summaries between S1 and the complete-case frame and the equal allocation are explicit assumptions.
2. Define 18 latent classes by expected number of distinct codes, from 0 to 110. Within class, diagnoses are independent Bernoulli draws, with odds proportional to a common class factor times a code-specific factor. Iterative scaling matches every visible code probability and class mean. The zero class has no codes. Calculate exact count probabilities through 21 by convolution.
3. Match the zero fraction and mean and require the reported quartile crossings. For the central fit choose weights close in relative entropy to a discretized lognormal reference based on the nonzero median and quartiles. For the other fits vary the second moment on the same grid using linear programming and iterate to feasibility. These are example fits, not distribution-free extrema. The fit uses no AR case counts, although the model choice was prompted by them.
4. Draw synthetic groups with replacement. Conditional on the class counts, generate binomial totals per class and code. This avoids individual records. Omit visible codes with fewer than 700 cases from the simulated screen. The sum of their probabilities of reaching five is below .0001 per group under these models, bounding the unconditional probability of any omission. This bound does not apply directly after conditioning. Check simulated means against closed-form binomial expectations.
5. Real diagnoses also cluster within organ systems, by sex and by hospital episode. Some are mutually exclusive. The model includes none of that structure. It demonstrates the importance of dependence without estimating the full joint distribution or reproducing the study’s adjusted regression.

Run `python -B src/simulate.py` using the [same environment and optional workbook argument](README.md#reproduction). [Calibration](src/mix.py) · [Simulation](src/simulate.py) · [Fitted profiles](results/profiles.csv) · [Moment and quantile checks](results/fit_checks.csv) · [All estimates and Monte Carlo intervals](results/simulated.csv). Seeds 19402–19404. A second run from the staged folder reproduced all outputs.
