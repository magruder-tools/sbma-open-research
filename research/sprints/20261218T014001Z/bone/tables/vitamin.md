# Can fracture history explain the vitamin D correlation?

**B08k · 18 December 2026, 07:26–07:32 UTC · AI-assisted, preliminary.** A conditional analysis of the same Japanese study. No independent confirmation of an effect of repeat length on vitamin D metabolism is implied.

**A binary fracture history cannot by itself account for the negative linear correlation between CAG length and serum 25-hydroxyvitamin D.** Conversely, the small correlation between repeat length and number of fractures can lose nominal significance with very little adjustment. Distinguish sign, size and statistical precision.

The [original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/), Discussion, already considers a metabolic explanation. Its Table 3 reports 13.2 ± 4.2 vs 15.8 ± 5.9 ng/mL in 20 people with a fracture history vs 89 without. [Supplementary Tables 2 and 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx) give 18 and 86 with CAG results, a repeat–vitamin D correlation of −.30 and a repeat–fracture count correlation of .194. We use the Pearson designation in S3, **the same 104 people**, sample SDs and conventional rounding. If those are different subsets or differently defined histories, the jointly constrained results need rechecking. The earlier [table alignment issue](README.md) makes that a real concern.

## What can be answered without the missing correlation?

Call repeat length X, serum vitamin D D and any history B. From the [two subgroup summaries](repeat.md), |r(X,B)| is at most .142 if lengths are integer. |r(X,D)| is at least .295. For correlations a = r(X,D), b = r(X,B), c = r(D,B), the partial correlation is

**(a − bc) / √[(1 − b²)(1 − c²)].**

The numerator stays negative for any possible c. Minimizing its standardized magnitude over c gives c = b/a and a minimum **√[(a² − b²)/(1 − b²)]**. The worst-case adjusted magnitude is therefore at least **.261**. A coarser calculation allowing continuous repeat measurements gives at least **.258**. The result holds regardless of how much vitamin D varies within the groups. It does not exclude age, mobility, time outdoors, adiposity, season, recruitment or reverse causation. The family of 25 correlations and rounding already put the unadjusted vitamin D result [close to a multiplicity threshold](repeat.md#multiplicity-changes-the-reading).

Even deleting the two and three people without CAG in the least favorable way leaves a slightly lower mean D among people with a fracture history. For m retained out of n, the mean can shift by at most s√[(n−1)(n−m)/(mn)]. Allowing rounding, the positive group can reach 14.631 and the negative group can fall to 14.645 ng/mL. That **0.014** separation is an arithmetic limit under the assumptions. The observed retained difference is unknown.

## The reverse question depends on what was counted

With the printed r(X,D) = −.30 and r(X,count) = .194, a vitamin D–count coefficient around **−.0312** would already bring the ordinary partial-correlation p-value to .05 (101 residual degrees of freedom). This conventional reference is illustrative for sparse counts. Making the partial coefficient zero requires a much larger negative correlation. Even taking favorable rounding, its magnitude would need to reach **.1935/.305 = .6344**.

Suppose the count is of **baseline** fractures and is zero for all 86 people without a history. Any variation in D among those 86 people is necessarily outside what can be explained by that count. We can bound how much of that variation could disappear with three missing CAG values.

| Hypothetical ceiling for D among the three excluded from the no-history group | Upper bound on absolute vitamin D–count correlation | Can the bound rule out full linear attenuation? |
|---|---:|---|
| 35 ng/mL | .4330 | Yes |
| 40 ng/mL | .4995 | Yes |
| 43 ng/mL | .5952 | Yes |
| 44 ng/mL | .6476 | No |

This is an **unverified sensitivity assumption**, chosen after seeing the reported moments. The limit of this particular guarantee is about 43.78 ng/mL. A higher ceiling does not prove full attenuation is possible. An incident or combined count can be nonzero in the no-history group and invalidates this argument. These calculations address statistical adjustment, without identifying a pathway.

## How to audit the bound

Let a and b now be retained D means for the 18 and 86. U and V are their within-group centered sums of squares. Set A = 18 × 86 / 104. A linear fit to a count constant in the second group must leave at least V unexplained. Thus the squared correlation is bounded by **[U + A(b − a)²] / [U + A(b − a)² + V]**.

1. With full positive-group mean μ, pooling retained and missing observations gives U ≤ 19 × 4.25² − 180(a − μ)². Maximizing U + A(b − a)² over a and allowing for rounding gives **H = 19 × 4.25² + 180A(b − 13.15)²/(180 − A)**. Throughout these scenarios b > 13.25.
2. Let m be the full no-history mean in [15.75, 15.85] and u the three omitted vitamin D values in [0, ceiling]. Then b = (89m − Σu)/86 and **V ≥ L = 88 × 5.85² − Σ(u − m)² − (Σu − 3m)²/86**. This follows by removing their deviations from the original sum of squares and recentering.
3. For any trial squared limit t in [0,1], (1−t)H − tL is convex in m and u. Its maximum on this box is attained at a corner. Symmetry leaves just eight distinct corner types. For the limits shown, all corner L values are positive. The code also computes a coarser bound by maximizing H and bounding V separately. At a ceiling of 40 that looser bound is .551 after upward rounding and gives the same sign conclusion.

**Impact 4/10** for researchers separating a blood association from a skeletal outcome. Confidence high in the conditional algebra, low in a metabolic explanation and uncertain for the unreported ceiling. Potential 6/10 if an independent cohort reproduces the adjusted association after accounting for diet, supplementation, season, body composition, mobility and age. Obtain the time definition for the fracture count and correlations on a common sample before any mediation interpretation. The actual 104-person covariance matrix would supersede these limits.

**Forecasts.** At 07:26 after seeing marginal associations, we expected a negative history-adjusted CAG–D correlation. The missing-value ceiling was developed subsequently to probe the reverse comparison. [Primary calculations](results/vitamin_primary.csv) · [Ceiling sensitivity](results/vitamin_sensitivity.csv) · [Code](src/vitamin.py). Run `python3 -B src/vitamin.py` with the same environment as [B08j](repeat.md).

[B08l · Testing the reported group comparisons](test-choice.md)
