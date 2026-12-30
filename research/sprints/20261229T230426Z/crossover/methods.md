# Methods and verification

This is a secondary analysis of published summaries. The [original questions](plan.md) record which details were already known. See the [findings](README.md), [count interpretation](counts.md), [parallel study](parallel.md) and [registry question](recordings.md).

## Replay

From this folder use Python 3.12, NumPy 2.3.5, SciPy 1.17.0, PyMuPDF 1.26.6 and a C++17 compiler named g++. Run with assertions enabled. Choose a new output directory.

```sh
bash replay.sh local-cache new-results
```

The [source list](sources.tsv) supplies original URLs, sizes and SHA-256 values. The reader restores a final newline on registry JSON if needed to match the saved client bytes. Main numerical outputs are checked before registry pages, which may change. If the live entries differ, inspect the date and fields separately with `python3 registry.py local-cache current-check --live`. A changed current entry cannot reproduce a historical version. [tables.py](tables.py) reads main Table 4 and supplementary Tables S4–S6. It preserves the order placebo, mexiletine, and the paired difference where given. Only published aggregates enter these calculations.

## Changes, order and adjustment

[changes.py](changes.py) compares the published coefficient with the mean and SD of the paired difference in S6. Raw intervals use t with 19 degrees of freedom. First- and second-period contrasts use independent-arm Welch intervals. The second period may reflect prior treatment. A separate two-sequence comparison subtracts 5 times the squared difference of the sequence means from 19 times the overall sample variance and divides by 18 to estimate the within-sequence variance. The sequence-adjusted standard error is the resulting SD divided by the square root of 20. The same calculation on the sum of the changes checks the carryover test using Var(M+P) = 2 Var(M) + 2 Var(P) − Var(M−P). Time contrasts use the half-difference of sequence-specific treatment contrasts. They need not match the paper's fitted period effects.

One apparent sign discrepancy concerns the CMAP temperature gap. In S4 period one, mexiletine goes from 1.86 to 1.10 mV with a printed change of +0.76. The analysis uses −0.76 as a labeled scenario consistent with the two levels, between-arm change and S6. The [arithmetic audit](results/arithmetic.csv) preserves the mismatch. This does not affect the functional or hand-count comparisons.

[sequence.py](sequence.py) subtracts the known five previously exposed patients from the ten who received mexiletine first. For each component, the remaining within-group sum of squares is the total within-sequence sum of squares minus the known subgroup's sum of squares and the between-group contribution. Bound the SD of a difference by the absolute difference and sum of the component SDs. Intersect with the variance budget among the 15 without prior use. Allow ±0.005 for printed summaries. For the within-order comparison, 2,048 SD intervals bound the largest absolute Welch statistic and greatest possible degrees of freedom separately. Taking the smallest resulting tail probability gives a conservative floor under this descriptive model. Prior exposure was not randomized.

[adjustment.py](adjustment.py) uses the identity 2 Cov(start,end) = Var(start) + Var(end) − Var(change). It fits first-period aggregate linear regressions with a common baseline slope and a sensitivity allowing separate slopes at the pooled baseline mean. Normal-error intervals are approximate. Power scenarios use a noncentral F distribution with one numerator degree of freedom and cross-check against the two-sided noncentral t where numerically stable. These scenarios use no new trial outcomes.

## Integer checks

[counts.py](counts.py) and [count.cpp](count.cpp) enumerate possible integer changes through sums and sums of squares. They distinguish the five prior users, the five other mexiletine-first participants and the ten placebo-first participants. Within each stratum the program pairs feasible histograms and bounds remaining squared differences using the rearrangement inequality. It combines only partitions consistent with the untreated group's squared differences. Independent Python permutations check the five-person groups. No frequency weighting of possible tables is assumed.

[first.py](first.py) independently checks the first period using frequency equations and counts hypothetical unrestricted randomized allocations. [score_check.py](score_check.py) independently enumerates ALSFRS-R change combinations, then requires baseline and follow-up scores between 0 and 48. The sum of baseline times change follows from twice that product equaling follow-up squared minus baseline squared minus change squared. A dynamic program checks the resulting sums, squared sums and products, pruning impossible states by Cauchy–Schwarz. Only ranges of aggregate outcomes are released. The [rounding qualifications](counts.md) are essential. No individual history is inferred.

These are exploratory calculations. Nominal tests do not account for the full sequence of research choices. Model contrasts, raw differences and recorded gains answer distinct questions. They cannot establish individual benefit or a treatment recommendation.
