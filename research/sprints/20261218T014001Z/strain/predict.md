# What predicts the rare strain-marker counts?

**X12g · 18 December 2026, 06:26–06:58 UTC · AI-assisted, preliminary.** Analysis of public mouse sequencing, [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) SRR17582218–29. W, D and T denote the nominal wild-type, disease-saline and treated groups. See the [primary discrepancy](README.md), [minority counts](reciprocal.md) and [same-lane checks](spatial.md).

**Result.** D and T have a few A/J-like bases where W has many. Even after conditioning on the amount of D or T RNA sequenced at a site, W predicts where the unusual bases occur. In the other direction, muscle from unrelated projects predicts the small W reference-base signal at least as well as D and T in some tests. These comparisons favor a contribution from RNA of a different composition. They cannot uniquely identify a donor or estimate an error rate.

**What was predicted?** At 06:26 and 06:30, after seeing total counts and marker enrichment, we predicted that W would outperform each target's own coverage in D and T, with per-library ratios near 0.003 and 0.001. Scoring rules were recorded at 06:50. After the main result, depth matching, removal of shared sequences and conditioning on target depth were added at 06:55. No new biological samples were used. The 13 chromosomes were selected in [prior work](README.md) because W was predominantly A/J-like there. Holding one out for prediction only protects against fitting the scaling parameter on that chromosome.

## Scores on unobserved chromosomes

At each of 32,926 eligible positions, count the minor and major **group-level base types** even if one is locally more common than the other. Include positions with no observations. Fit total minor votes / total predictor votes in the other 12 chromosomes. Scale each predictor by that factor in the held-out chromosome, mixing in 30% of a constant event rate per eligible position estimated in training. Compare the Poisson log score against that constant rate, in bits per observed minor vote. Higher is better. A gene's constant expectation is proportional to its number of positions. These are predictive scores. Votes can share reads and genes, so the scores are unsuitable as likelihood ratios for a specific causal mechanism.

| Target | Votes | Other group predictor | Bits/vote | Own majority | Gain, total bits | Chromosomes ahead | Gain excluding five best genes |
|---|---:|---|---:|---:|---:|---:|---:|
| D A/J-like | 155 | W A/J-like | 1.278 | −0.056 | 206.7 | 11/13 | 147.5 |
| T A/J-like | 110 | W A/J-like | 1.134 | 0.197 | 103.0 | 11/13 | 63.5 |
| W reference | 195 | D + T reference | 2.412 | −0.127 | 495.1 | 12/13 | 163.3 |

Gene scores across 6,041 genes. Exclusions subtract contributions without refitting. External predictors use total two-base coverage, including both alleles. In W the diet study's A/J-labeled quadriceps score 2.397. This comparison uses RNA abundance and cannot authenticate those labels. [Study definitions and limitations](methods.md) · [Full score grid including site-level, 10% and 50% background and stricter mapping](results/x12_prediction.csv) · [By chromosome](results/x12_chromosomes.csv) · [Influence](results/x12_score_sensitivity.csv)

## What breaks under challenge?

* **Equal opportunity to predict.** Thin each eligible predictor to 1,900, 5,500 or 40,000 votes without replacement, skipping impossible depths. At 1,900 votes the advantage of W over independently sequenced MN1 cells in T is small, 0.56 vs 0.48 bits per vote. Signal quality also differs by read length, protocol and expression. Repeated thinnings measure matching-depth variability conditional on collected votes. They are not uncertainty intervals across animals.
* **Remove shared R2 sequences.** Exclude all tracked votes for any 151-base sequence found in both W and D/T in the [750,000-record blocks](reciprocal.md), using 128-bit digests. This requires a qualifying marker observation in both sets and does not require the same marker, tile or nearby position. The main counts drop to 122 D, 98 T and 147 W. At 40,000 predictor votes each, the 200-draw mean scores for W vs own are 1.09 vs −0.04 in D and 0.91 vs 0.21 in T. At 1,900 they are 0.33 W vs 0.29 MN1 in T.
* **Allow base errors to vary.** At sites observed in the target, model minor vs major counts by binomial regression on substitution indicators, log(1 + target depth) and its square. Add one log(1 + predictor votes) variable. Use a penalty of half the sum of squared coefficients excluding the intercept and the same chromosome splits. After removing shared sequences, W adds 59.6 bits in D and 17.6 in T, with gains on 11 and 10 chromosomes. For the reverse comparison unrelated muscle adds **56.5** bits vs **44.2** for D + T. Unmodeled sequence context, strain variation and mapping can still matter. A first limited-memory optimizer failed a gradient check. Newton fits passed a stricter check. A separate scoring implementation reproduced all 33 primary full-depth gene scores at 30% background.

[Depth-matched scores](results/x12_thinning.csv) · [Conditional models](results/x12_conditional.csv)

## A simple symmetric model overshoots

The ratio of A/J-like votes per D library to those per W library is (155/3)/(62,046/4) = 0.00333. In T the corresponding ratio is 0.00142. If all those D and T votes came from W and the per-library-pair transfer factors were symmetric, W would have 4 × [(155/3) × 54,703 + (110/5) × 75,173] / 62,046 = **289 reference votes**. We observed **195**. Stricter mapping gives 246 vs 177. Directional differences, sampling, different true tissue signals or the model itself could explain the discrepancy. Do not subtract these ratios as estimated contamination. [Calculation](results/x12_symmetry.csv)

**Impact 5/10** for reanalysts deciding how much weight to give trace markers. High confidence in the calculations, moderate in a mixed contribution, low in any single source. Separate index and sample records would distinguish explanations better than additional predictive models on these same libraries.

## Reproduction

After [X12f](reciprocal.md), use its scratch and track directories. Run both commands with the same new results directory. The second uses the first as a numerical check. NumPy, pandas and SciPy are required.

```sh
python3 -B src/vote_model.py /path/to/scratch /path/to/scores
python3 -B src/vote_challenge.py /path/to/scratch /path/to/tracks /path/to/scores
```

[Primary code](src/vote_model.py) · [Stress tests](src/vote_challenge.py)
