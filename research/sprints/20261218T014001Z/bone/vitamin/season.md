# Can the time of year explain the vitamin D gap?

**B09c · 18 December 2026, 07:46 and 07:58–08:00 UTC · AI-assisted, aggregate analysis.** A clarification to [B09a](README.md). The study period alone was insufficient, but the supplement provides blood-draw season by disease group. It gives no such cross-tabulation by fracture history.

**The three recorded season categories cannot eliminate the SBMA–control contrast.** Even extreme rearrangements of serum values within the reported margins leave at least **3.17 ng/mL** of the difference after ordinary linear season adjustment. For the smaller fracture-history comparison, a strong imbalance could explain the result mathematically. The distinction comes from knowing which participants were sampled when at the group level.

[Kawase et al., 2025, Methods, Results p. 5 and Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/) report serum 25-hydroxyvitamin D in ng/mL. [Supplementary Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx) gives the counts. We checked both and reproduced the reported exact contingency test, p = .89568, by summing table probabilities. A large p-value alone cannot bound the adjustment.

| Group | Spring or autumn | Jan–Mar | Jul–Sep | Mean ± SD |
|---|---:|---:|---:|---:|
| SBMA | 63 | 25 | 21 | 15.4 ± 5.7 |
| Controls | 13 | 5 | 3 | 19.4 ± 4.9 |

## A bound without a seasonal effect estimate

Fit an intercept, a group indicator and two indicators for the three categories, assuming the same people contributed to both tables. No assumption about individual allocations of vitamin D values is needed. Let a, b be the count vectors, n, m their totals, and v = a/n − b/m. The scatter of the three indicators after removing the group means is

**K = diag(a + b) − aaᵀ/n − bbᵀ/m.**

Drop a reference category or use a pseudoinverse. Both give **k = vᵀ K⁺ v = 0.0001283731**. If u is the fitted vector of season coefficients, the change in the group difference is vᵀu up to sign. The fitted within-group sum of squares uᵀKu cannot exceed W, the total within-group sum of squares of vitamin D. Cauchy–Schwarz then gives **|change| ≤ √(kW)**.

Allowing for rounding, W ≤ 108 × 5.75² + 20 × 4.95² = 4,060.8. The gap before adjustment is at least 3.90. The maximum change is **0.72201**. Enforcing the two variance budgets separately gives 0.72190. Before calculation we predicted that more than 2 ng/mL would remain. These bounds do not address unmeasured gradients within a season.

For an ordinary equal-error-variance regression test, an adjustment of size z consumes at least z²/k of W. The smallest possible absolute t is bounded below by

**√{126 × (3.9² − kW) / [W × (1/n + 1/m + k)]} = 2.83**,

by minimizing over z at z = kW/3.9 using the upper bound on W. Thus the conventional two-sided p cannot exceed .00543 under this model. This is a sensitivity calculation and does not certify the model’s standard errors. No correction for selection across analytes is implied.

A separate check allows **different seasonal patterns in each group**. Standardizing each group to the combined sample’s seasonal proportions changes the difference by at most **0.6961 ng/mL**. For target proportions h and group counts a, bound the shift by the group SD × √[(n−1) Σ(hᵢ−aᵢ/n)²/aᵢ], then sum the two bounds. Standardizing to calendar weights (½, ¼, ¼), further from the control sample, still leaves at least 1.36 ng/mL.

## The missing fracture-history cross-tabulation

The same study reports 13.2 ± 4.2 vs 15.8 ± 5.9 for 20 people with and 89 without prior fractures. In an **artificial example**, assign 12 of 20 and 13 of 89 to winter, with the remaining counts chosen to fit S1. Set both groups’ winter means to 10.95 and the other seasonal means to 16.68. The adjusted difference vanishes. We verified that this can also accommodate the printed group means, SDs, pooled mean and SD, and 89 of 109 below 20. This example was deliberately constructed and does not test the entire study or represent recovered patient data.

How exceptional is the required scheduling? Enumerate all 231 ways to distribute 20 prior histories over the three fixed season counts. Give the seasons a common mean pattern with winter lowest and summer highest, allowing ties. For a fixed seasonal range R, the maximum deficit is R times the larger of the excess winter proportion and the shortfall in summer proportion, floored at zero. This follows by putting the middle mean at either endpoint.

| Assumed maximum seasonal range | Tables allowing a deficit of 2.6 | Probability of such tables under exchangeable assignment of history |
|---|---:|---:|
| 4 ng/mL | 15 | 1.13 × 10⁻⁹ |
| 6 ng/mL | 45 | .0000701 |
| 8 ng/mL | 66 | .00304 |
| 10 ng/mL | 78 | .0136 |

The ranges are **scenarios**, with no SBMA-specific range imposed. These probabilities only describe random assignment to the known margins. Specialty-clinic scheduling, injury, mobility and time outdoors could all violate exchangeability. The enumeration supplies necessary conditions based on range and counts. It does not require every qualifying table to satisfy all outcome moments.

**Impact 5/10.** For laboratory replication, simple three-category adjustment cannot explain away the disease-group contrast. Request actual collection month by prior fracture and measure outdoor exposure and adiposity jointly. High confidence in the algebra conditional on aligned samples. Limited confidence about behavior or mediation. Potential 6/10 with direct follow-up across seasons and replication. This study alone cannot establish a disease-specific alteration of vitamin D metabolism.

Run `python -B src/season.py` using the [same environment](README.md#sources-calculation-and-rerun), with no survey files needed. [Code](src/season.py) · [Regression](results/season_linear.csv) · [Standardizations](results/season_targets.csv) · [All ranges and unordered alternative](results/season_history.csv) · [Artificial example](results/season_example.csv). The code also verifies the regression variance factor against a full design matrix and minimizes the t-statistic numerically.
