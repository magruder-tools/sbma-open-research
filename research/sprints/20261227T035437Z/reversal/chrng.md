# A mixture that fits three RNAs predicts far too much of a fourth

**27 December 2026 · Post hoc check on six untreated mice, [GSE305396](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396).** [Prediction, cell definitions and caveats](nuclei.md) · [Aggregate check, standard Python](certificate.py)

**A rare wild-type population with detectable Chrng can mimic the Sln and pump totals in two mice, but the model then predicts at least 136 and 161 times as much Chrng as was recorded.** More flexible mixtures can fit all four. The distinction matters because increasing the abundance of a *fixed* cell state should also increase its other signals.

Chrng encodes a fetal acetylcholine receptor subunit and can be re-expressed after muscle denervation. It is a marker of interest, not a definitive indicator of denervation in a nucleus. A single wild-type sample, WT2, was unusual for both Sln and Chrng. Could differences in how much of this population was captured account for the mutants' high Sln?

## First count the overlap

In the structural muscle subset, nuclei with detectable Chrng contain **45 of 243** Sln molecular counts in WT2. The corresponding mutant figures are **1/144, 1/316 and 5/967**. Only seven of 1,427 observed mutant Sln counts are in nuclei with detectable Chrng. These are descriptive counts. A missed transcript, different nuclei from the same fiber, a difference in RNA capture or timing of expression can separate the two signals. The data cannot establish that the remaining nuclei came from innervated muscle.

## A simple inequality anyone can check

In each wild-type mouse separately, divide nuclei by dominant myosin transcript, allowing ties, then by detection of Chrng. In all **21** occupied groups the following inequality holds for the recorded totals.

```
Sln ≤ 0.00213 × Atp2a1 + 0.284 × Chrng
```

In groups without detected Chrng the largest Sln/Atp2a1 is 1/471. In those with Chrng the largest Sln/Chrng is 45/159. Round both upwards. Multiplying all counts in any group by the same nonnegative weight preserves the inequality, as does adding weighted groups. Thus it also holds for **every** such mixture, even before checking Atp2a2.

| Mutant | Actual Sln | Largest allowed by this inequality given Atp2a1 and Chrng | Observed / limit |
|---|---:|---:|---:|
| 1 | 144 | 46.64 | 3.09 |
| 2 | 316 | 75.27 | 4.20 |
| 3 | 967 | 79.07 | 12.23 |

This is an upper bound from one reference partition. It is not a tolerance interval for new healthy mice. [All source groups](results/ref_profiles.csv) · [Six animal totals and subsets](results/nuclear_sums.csv)

## What if the mixture is allowed to choose the most favorable groups?

Match both pump totals and Sln. Among nonnegative mixtures that do this, minimize Chrng. The minima for the first two mice are **409.54 versus 3 observed**, and **971.49 versus 6**. No exact three-RNA fit exists for mouse 3. Allowing each of the three fitted totals to differ by up to 25% gives lower limits of 77.7, 100.4 and 412.7 times the observed Chrng respectively, rounded down. This is a sensitivity exercise. The choice of 25% is illustrative.

**A real counterexample.** The four-marker and depth subdivisions in the [original test](nuclei.md) both permit all four totals, even with a constraint on total captured molecules. The simple inequality fails in 11 of 86 and 10 of 122 wild-type groups respectively. Smaller groups can isolate rare states and sampling zeros. Restricting the references to broad groups or imposing literal zero expression would overstate the evidence.

**What the data distinguish.** Expansion of the observed Chrng-positive reference population alone is hard to reconcile with the counts under this model. Unobserved states, other composition changes and changed expression within a cell state remain plausible. The affected nuclear cohort did not receive treatment. A direct follow-up should measure Sln, both pumps and an innervation marker in the same typed fibers across mice, including the treated condition, and link them to SERCA protein and force or relaxation measurements. A mixture that fits without changing expression within each type would weaken the mechanistic interpretation.

[extra.py](extra.py) computes minima, maxima and dual checks. Use the same arguments as [nuclei.py](nuclei.py). [Results](results/extra.csv) include the full grid. Rows marked infeasible already fail the first three constraints. A missing fit is not an infinite Chrng forecast. The Chrng totals were known when the test was proposed. Chrng detection enters the definition of the groups, but its quantitative total was excluded from the three fitted variables. This is a consistency test within one data source.
