# A failed attempt to refute the vitamin D comparison

**B08l · 18 December 2026, 07:30–07:34 UTC · AI-assisted and exploratory.** Results from the same study as [B08c](README.md) and [B08k](vitamin.md).

The vitamin D difference in [Kawase et al., Tables 3 and 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/#ene70457-tbl-0003) is compatible with an ordinary **unequal-variance** comparison. The observed discrepancies in the baseline functional table should not be generalized to the biochemical and body-composition tables.

The cohort has 20 people with a history of fragility fracture and 89 without. Vitamin D was 13.2 ± 4.2 vs 15.8 ± 5.9 ng/mL. The authors report p < .05 and label the comparison an unpaired t-test. With the printed values, equal-variance and Welch tests give different results. A second row shows why this matters in both directions.

| Comparison by history | Report | Equal-variance p | Welch p |
|---|---:|---:|---:|
| 25-hydroxyvitamin D | <.05 | .0650 | .0268 |
| Homocysteine | .06 | .0102 | .0604 |

At 07:30 we predicted a closer match with Welch for vitamin D after inspecting the tables. We then tested **every continuous measure** across the two tables. Each has two contrasts, SBMA vs healthy controls and past fracture vs none within SBMA.

| Table | Measures | Comparisons | Equal variance excluded even with rounding | Welch jointly compatible |
|---|---:|---:|---:|---:|
| 3, biochemical | 12 | 24 | 7 | 24 |
| 4, body composition and density | 14 | 28 | 8 | 28 |
| Total | 26 | 52 | 15 | 52 |

**What “compatible” means.** First allow half of the displayed final digit in each mean and SD. Bound t using the largest and smallest possible group difference and standard error. For Welch, bound the degrees of freedom using the ratio of contributions to the variance. They reach their maximum when that ratio equals the ratio of group degrees of freedom, or at the nearest endpoint if that value is unavailable. These outward bounds exclude an equal-variance test for the vitamin D contrast even at the best rounding, p ≥ .0534. All 26 pooled mean and SD ranges overlap their corresponding published totals.

Then search separately for each measure for one common set of continuous subgroup and control moments that reproduces both printed tests under Welch while ensuring the recombined group also matches its printed mean and SD. All 26 had solutions. Verify each solution separately with SciPy's t-test from summary statistics and a second pooling implementation. This stronger check avoids assuming the same number could round in opposite directions for two comparisons. It does not impose relationships between distinct measures. An initial numerical check incorrectly required a positive margin away from zero for P values displayed only as upper limits. Four tiny P values failed that extra criterion. The corrected check uses the printed upper bound and independently checks strict positivity.

**Impact 4/10** for reviewers and evidence syntheses. High confidence in the arithmetic, moderate in the inference about test choice. Different tests, exclusions or more precise values might also fit. This exercise supplies neither the original observations nor evidence of a causal vitamin D effect. Use the unequal-variance reconstruction as a sensitivity analysis. Report the test variant and sample size with each comparison.

[All test intervals](results/unpaired.csv) · [Pooling](results/group_pooling.csv) · [Joint check by measurement order](results/joint.csv). The slack is a numerical diagnostic within rounding ranges. The script deliberately exports no unreported candidate means. Run `python3 -B src/unpaired.py` and `python3 -B src/joint.py` with NumPy, SciPy and requests. Both use the checked [source XML](src/aggregate.py) with the same optional cache convention as [B08c](README.md). [Interval code](src/unpaired.py) · [Joint search](src/joint.py)
