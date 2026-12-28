# How much of the muscle RNA difference remains?

**Working results, 27 December 2026 UTC · Post hoc analysis of a mouse study.** [Kuo et al., Fig. 3 and Methods](https://insight.jci.org/articles/view/203215) · [Supplemental Table 4](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) · [First question](../questions.md) · [Panel](results/panel.csv) · [Code](contrast.py)

**A treatment shift can be statistically clear and still leave a large gap.** In 52-week tibialis anterior muscle from AR113Q mice treated from week 26 with an AR-targeted antisense oligonucleotide (ASO), two transcripts involved in calcium handling stand out. Each treatment contrast is toward the wild-type value. On the fitted log₂ scale, Atp2a1 (SERCA1 pump) moves about three quarters of the way, while Sln (sarcolipin, a regulator of calcium transport) moves about one seventh. Both were selected after examining many genes.

| RNA | Disease gap D | Treatment shift T | Estimated residual D + T | Fraction closed on log₂ scale |
|---|---:|---:|---:|---:|
| Atp2a1 | −1.151 | +0.861 | −0.290 | 75% |
| Sln | +4.940 | −0.684 | +4.256 | 14% |
| Eda2r | +1.014 | +0.142 | +1.156 | −14% |

The estimates come from bulk RNA in four mice per group. They say nothing directly about active pump protein, the number of inhibitor molecules per pump, calcium cycling or therapeutic benefit. The source uses a differential-expression rule. The following magnitude checks are our own.

## Why distinguish zero change from a large reversal?

D compares vehicle-treated mutant with vehicle-treated wild type. T compares ASO-treated mutant with vehicle-treated mutant. For a gene elevated in disease, a movement of at least half the original log gap toward wild type requires T + 0.5D ≤ 0. This necessary condition also allows overshoot. For Eda2r, the observed expression shift has an adjusted P of .516 against zero. In contrast, T + 0.5D = +.649. Even adding its two marginal standard errors with the same weights gives a one-sided normal 95% lower limit of +.313. This pointwise check disfavors a large reduction under the source model. It cannot establish no change. Eda2r **does not clear** our much broader multiple-testing correction.

## A conservative screen and its limitations

We define a fraction q of the log gap as closed when the remaining absolute distance is less than (1−q) times the starting distance. A log midpoint corresponds to a geometric mean on the original scale. A half-gap cutoff is illustrative and has no known clinical calibration.

For each orientation s = ±1, require sD above the chosen minimum. The following inequalities are strict. Crossing a statistical threshold requires support for all relevant inequalities.

- **Short.** s(T + qD) > 0. Too much of the original gap remains on the original side.
- **Near.** s(T + qD) < 0 and s(T + (2−q)D) > 0. The residual is within the band.
- **Beyond.** s(T + (2−q)D) < 0. The residual lies outside the band on the other side.

We use the largest possible standard error SE(T) + w SE(D) for each T + wD, from the covariance bound. The code uses a one-sided normal upper tail for favorable estimates and assigns one to all others. Use the maximum component P for a conjunction. Double the smaller P across orientations. Apply Bonferroni over 15,589 genes × three bands × three thresholds (.25, .50, 1) × two minimum gaps (zero and log₂1.5). At q = 1 the open near band is empty. It still counts toward the penalty. This accounts for the displayed screen under the marginal Wald model, without requiring independent genes. No correction can repair a poor small-sample error model or undisclosed selection outside this screen.

- At 50%, 41 genes pass as short under the zero minimum, including Sln. Thirty also clear the 1.5-fold disease minimum. No gene clears the much more demanding two-sided near condition.
- At 25%, three genes clear the near condition, **Atp2a1, Actn3 and Stom**. The conservative screen can miss many genuine reversals.

[Counts by rule](results/summary.csv) · [Half-gap selections](results/half.csv) · [Quarter-gap selections](results/quarter.csv). Selection files use the zero minimum. Source rows are one-based. Run `python contrast.py jci.insight.203215.sdt4.xlsx` with Python, NumPy, pandas, openpyxl and SciPy.

## Next check recorded at 06:16 UTC

We have seen the workbook estimates and initial Eda2r checks. The first predictions were about Eda2r. The calcium pair was chosen from these results, with knowledge of the [prior fiber-composition work](../../20261218T014001Z/calcium/). We expect the Sln to Atp2a1 RNA ratio within treated muscle to remain high compared with wild type, even if one animal per group is excluded. This check should eliminate a shared sample scaling factor. We expect a contrast between the two genes under median ratios. Test whether it survives other scales, and whether a change in fiber mix or denervation can mimic the pattern. Specify which of those hypotheses are actually distinguishable with available data.

[Count reanalysis · Which conclusion survives changing the pump RNA?](ratio.md)

[Untreated nuclei · Can a rare cell group explain the pattern?](nuclei.md)

[External checks · What do denervation, acute injury and other disease models show?](external.md)

[Further controls · Aging, unloading, ALS and both treatment arms in human induced muscle](holdout.md) · [Open follow-up plan](ar-plan.md)
