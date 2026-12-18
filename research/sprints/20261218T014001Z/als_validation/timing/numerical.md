# P54g · Adversarial overlap check

AI-assisted, exploratory, 18 December 2026 UTC. This secondary calculation adds assumptions to the [simpler exact check](checks.md). The [numerical code](envelope.py) and [aggregate results](envelope.csv) limit a simple unadjusted relationship. No independent patients are added.

## What the numerical test permits

Allow every mark to move within a conservative box consistent with the accepted colored pixels. Separate mandatory witnesses on a column by more than the allowed span. The 109 UKB observations have integer years and a single mark off the integer grid has to explain the isolated cluster between −8 and −7. Two option sets apply to all remaining integer marks.

* In the wide option (`all_hidden_scores_in_axis=True`), let each have any score between the plot limits −5 and 119, on any of the possible integer years.
* In the pigment option, assume even a hidden mark would have at least one nearby purple pixel. This permits an arbitrary multiplicity at a visible mark. It could fail with overpainting or if a point was excluded.

Both use the plot range of years −14 to −2, exactly 110 marks, no jitter and symmetric glyphs as in cell 42. Pixel dimensions, filtering and plotting conventions are assumptions. The separate certificate in P54h uses integer arithmetic after selecting pixels and does not need these additional restrictions on hidden scores.

## Test of a candidate correlation

Let u and v be horizontal and vertical coordinates shifted by trial centers, with horizontal direction reversed for the negative test. Write X and Y for the truly centered vectors. Suppose their means in shifted coordinates are within δ and h of zero. For a target positive correlation ρ choose a geometric grid of scales t spanning the possible norm ratio ||Y||/||X||, with adjacent ratio R. Two mandatory years 12 apart and two mandatory score boxes more than 60 apart give lower norm bounds of 12/√2 and 60/√2. Upper bounds use √110 times half of the full axis range. Hence t from 0.4 to at least 82 suffices.

The nearest scale on the log grid is within a factor √R. If the correlation reaches ρ, at that grid point

```
2 X·Y ≥ q (t ||X||² + ||Y||²/t),   q = ρ / cosh(log(R)/2).
```

Expanding about the trial centers, a necessary condition is

```
sum[2 u v − q(t u² + v²/t)] + 110 [2δh + q(t δ² + h²/t)] ≥ 0.
```

For each mandatory box maximize the term in brackets. At a fixed year this is a concave quadratic in v, solved by clipping its optimum to the interval. For the one 2D box the interior quadratic is indefinite, so check every edge. For each optional mark relax the problem by allowing the best of all feasible boxes. To impose the horizontal mean constraint more tightly we may add λu to each term and 110δ|λ| to the upper bound, for **any** λ. The algorithm tries zero and several small bisection steps in multiplier space. The exact optimizer is unnecessary. It bounds the off-grid multiplier contribution separately using the most favorable endpoint.

Cover all possible score means with cells of width 0.5 or 1 and test both directions. The specified-mean calculation uses −6.4 ± .05. The free-mean calculation covers the outer range of possible means in cells of width .4. The extra single-wide-cell calculation is a deliberately loose failed check. If the maximum upper bound is negative, that candidate is excluded under the assumptions. A nonnegative maximum is inconclusive. Computations here use floating point and the recorded margins. No upper bound is a point estimate.

| Maximum span | Permitted extra scores | Year mean | Excluded R² at or above | Inconclusive at |
|---|---|---|---:|---:|
| 20 px | Entire score axis | Free, covered by cells | .68 | .65 |
| 20 px | Entire score axis | Reported | .65 | .60 |
| 20 px | Near pigment | Free, covered by cells | .60 | .55 |
| 16 px | Entire score axis | Free, covered by cells | .65 | .60 |
| 16 px | Entire score axis | Reported | .60 | .55 |

For example, placing all possible year means in one wide cell cannot exclude .74 at 20 pixels. Refining that same region can exclude .68. If the mark origins, count, alignment or support assumptions fail, rely on the regression specification and group composition alone.
