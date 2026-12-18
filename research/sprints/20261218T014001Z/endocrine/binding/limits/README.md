# H03d and H03h | How far can the free testosterone result travel?

AI-assisted, preliminary evidence · 18 December 2026, 09:30–09:35 UTC · Human study summaries and conditional mathematical bounds

**At usual binding-model settings no possible pairing of the published German testosterone and binding-protein distributions gives a calculated mean free testosterone as high as the NIH trial’s measured baseline mean.** This is a warning about generalizing a hormone profile across studies. It does not show an error in either report. The studies sampled different men, and one side of this comparison is a calculation.

## H03d | A prediction using the German data

I predicted an upper bound below 12 ng/dL at albumin 43 g/L before fitting the inequality. These are outer limits on the **sample mean of a calculation**, using the component measurements. No albumin result for the cohort was available in the reports I checked.

| Model assumption | Paired n | Lower to upper bound in ng/dL¹ |
|---|---:|---:|
| Albumin 43 g/L | 29 | 7.55 to 10.31 |
| Albumin 43 g/L | 28 | 7.17 to 10.56 |
| Albumin 35 g/L | 28 | 7.69 to 11.88 |
| Albumin 30 g/L | 28 | upper 12.95² |
| Albumin 43 g/L and 20% lower SHBG affinity | 28 | upper 11.52 |

¹ Outward rounding. For any albumin values **at least** the stated value, the corresponding upper bound holds by monotonicity at fixed affinities. These intervals are conservative and need not be attainable.
² At albumin 30 g/L the upper bound is 12.95. Neither 12 nor any other number in this table is offered as a diagnostic cutoff.

[Steinmetz et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9217903/#Tab2) report testosterone (T) 5.59 ± 2.07 µg/L and sex hormone-binding globulin (S) 60.3 ± 21.1 nmol/L, each n=29 in 30 men with SBMA. The apparently overlapping [dissertation, Table 7, printed pp. 22–23](https://doi.org/10.18725/oparu-37992) gives ranges of 2.41–10.5 µg/L and 23.32–97.4 nmol/L. Both sources inspected in [B06](../../../hormones/). We assume these summaries describe the same specimens. Different visits would break the range argument. The disputed product and reference labels in B06 are unnecessary for this calculation.

The [NIH trial, laboratory methods and Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/#T2) measured free T by equilibrium dialysis at baseline. The two groups of 25 were 14.5 ± 4.8 and 13.2 ± 5.2 ng/dL, giving **13.85** overall. [Rhodes et al., Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC2792370/) report 14. The NIH cohorts probably substantially overlap. Their agreement is not independent replication. Baseline and follow-up assays must also be distinguished. See [T19](../../../T19/).

## How to prove a bound without seeing the pairs

For free T denoted f, use the [binding model](../) with all concentrations except albumin in nmol/L. Here k is the SHBG association constant in reciprocal nmol/L, equal to 1 by default, and N = 1 + 36,000 × albumin in g/L divided by 69,000.

`T = N f + S k f / (1 + k f)`

This gives a quadratic in f with a unique positive root. Seek a quadratic sum q with constant, linear and squared terms in T and S but no cross-product. Its average is controlled by their separate first and second moments. We search for coefficients on a grid, then verify the inequalities **for the entire continuous rectangle**. For an upper bound, q must be nonnegative and the following expression must be nonnegative throughout. A nonpositive expression suffices for a lower bound.

`N k q² + (N + k(S − T)) q − T`

The [exact check](verify.py) subdivides the rectangle and uses rational Bernstein coefficients to establish each sign. We allowed 8.30–36.70 for T and 23.25–97.50 for S, wider than the printed ranges after allowing conversion 3.467–3.470 and rounding. We allow either common SD divisor. With n=28 we subtract the worst possible unmatched contribution separately for each margin before dividing by 28. The omitted values can differ. [A second algorithm](tilecheck.py) compares quadratic extrema against the positive root at rectangle corners by monotonicity. It checks the same 16 inequalities over 1,068,354 terminal rectangles in double precision. Replacing the albumin molecular weight with 66,500 also preserves the main conclusion.

## H03h | Reverse the question

Could the NIH assay values behave as if calculated by the same equation with the German SHBG distribution? This check came **after** seeing the forward result. Use the NIH baseline total T means of 627 and 625 ng/dL, and the free T summaries above. Allow rounding, equal group sizes and either within-group SD convention.

Let w = k f/(1+k f), m = mean f and s = its empirical SD. Because f is nonnegative, an exact first-order expansion with remainder gives

`mean(w) ≥ k m/(1+k m) − k²s²/(1+k m)²` and `SD(w) ≤ k s/(1+k m).`

The remainder uses 1/(1+k f) ≤1. The SD bound follows by centering w at the value corresponding to m, which gives a second moment at least as large as centering at its own mean. The first inequality bounds the occupancy-weighted SHBG mean because mean(Sw) = mean(T) − N m. Cauchy then bounds mean(S) by adding SD(S) × SD(w) to this numerator before dividing by mean(w).

* With albumin 43 g/L and k=1, the occupancy-weighted S mean is at most 33.98 nmol/L. If SD(S) is at most 21.15, its unweighted mean is at most **42.16**, well below 60.28. To permit a mean of 60.25, SD(S) would need to be at least 67.92 under this equation.
* At albumin 35 the corresponding limit on the unweighted mean is 48.62. Simultaneously setting k=0.8 and scaling all free T values down 10% at that albumin raises it to 62.42. The inequality then loses its exclusion. These are sensitivity choices. None is an empirical assay correction.
* The NIH assay could differ systematically from a calculation. [Fiers et al., abstract](https://pubmed.ncbi.nlm.nih.gov/29618085/) found that a Vermeulen calculation tended to overestimate equilibrium dialysis in their comparison. The direction could make the gap here harder to explain, but there is no direct validation in either SBMA sample. Binding affinity, nonlinear model assumptions, liver status, cohort selection and sampling conditions all matter.

**6/10 for assay harmonization.** High confidence in the conditional inequalities and low confidence in any specific physiological explanation. A reviewer should describe high free T as measured in the NIH sample. Potential **7/10** if paired equilibrium dialysis, total T, SHBG and albumin, run on common specimens from both sites with the same reference controls, separate method differences from reproducible between-cohort differences. No clinical treatment inference.

Run `python3 find.py`, `python3 verify.py`, `python3 tilecheck.py`, and `python3 reverse.py` here with NumPy, pandas, SciPy and SymPy. The exact check also works by itself on [the saved coefficients](numbers.csv). [Limits](bounds.csv) · [Reverse scenarios](reverse.csv). These use no individual records.
