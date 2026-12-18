# If the marker changes after symptoms begin

**G17 · 18 December 2026, 04:26–04:30 UTC.** An exploratory counterexample to interpreting an adjusted association as a pre-onset signal. This uses the same [UK study](README.md), slope estimates and illustrative nested covariance model as the [main checks](methods.md). The numbers below are chosen mathematical examples. They do not estimate a rate of change in blood.

Suppose Figure 4C uses 37 rows, the two onset regressions in 4D use 32 of them, and the 32 retain 40% of the centered repeat-length sum of squares. Set the repeat-length and MI correlation in those 32 to .19. All three fitted lines and marginal P labels can hold. In this example the length-adjusted MI correlation with age at onset is −.360, nominal P = .0464.

**Two models fit the same three-variable covariance matrix.** Write X for repeat length, M for blood MI, Y for onset age and T for age at blood draw. Use centered variables with independent residuals within each model.

1. A stable marker M enters a linear onset model alongside X. The fitted M coefficient is −27.2 years per full index unit.
2. Onset depends on X and an independent residual. The marker changes only after onset according to M = ηX + d(T−Y) + error, where η ≥ 0. Write T = κY + independent variation. At κ = 0, a drift d of .00478 index units per year reproduces the same association. At κ = .5 it takes .00956. At κ = 1, duration no longer covaries with onset at fixed X and this explanation fails.

The example deliberately puts the adjusted result near .05. If T has no direct X dependence beyond Y, the nonnegative η condition requires u = r(X,M) ≥ bc, where b = r(X,Y) and c = r(M,Y). Both conditions hold for u between approximately .1837 and .2020 in this example. This narrow interval disappears for hypothetical n ≤ 26 or a stricter .025 cutoff throughout n = 4–39. These limits apply to the stated timing model. Allowing T to depend separately on X changes them.

To see why, the adjusted slope of M on Y is g = (SD M / SD Y)(c−bu)/(1−b²). Then d = g/(κ−1), and η = (SD M / SD X)(u−bc)/(1−b²). The strongest negative adjusted correlation under η ≥ 0 occurs at u = bc. The ratio SD M / SD Y follows from c divided by the marginal slope of Y on M.

[Four scenarios](duration.tsv) and [thresholds](duration_limits.tsv) can be checked with `python3 duration.py`. The script sets the X standard deviation to one, allows the residual spread of T to equal that of Y after adjusting for X, and verifies both models by matrix multiplication. A mean draw age of 60 and bounded orthogonal factors illustrate that all durations can be positive. Only continuous moments are matched. No draw ages or individual records were recovered. [Timing of predictions](duration-forecasts.txt).

The scenario assumes all relevant blood draws follow symptom onset. Fratta et al. report genetic diagnosis before symptoms in 10.8% of participants. This leaves actual MI sampling dates unresolved. If some assays used pre-onset blood, the duration term would require modification. Blood drawn before the clinical event or repeated measures with known collection dates would help distinguish a stable predictor from a change following onset.
