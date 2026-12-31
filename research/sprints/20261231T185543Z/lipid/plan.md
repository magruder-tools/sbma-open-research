# Does plasma S1P follow the respiratory trajectory?

**Decision record, 31 December 2026 UTC.** Written after inspecting the paper, figures, published correlations and [earlier functional-scale analysis](../../../biomarker-cross-checks/README.md), before extracting the respiratory plots or computing respiratory change statistics for this analysis. This is exploratory secondary work.

Jung, Seok and colleagues ([J Clin Neurol 2026](https://doi.org/10.3988/jcn.2025.0556), Table 1, Table 2, Fig. 5 and Supplementary Fig. 3) measured plasma sphingosine-1-phosphate (S1P) twice over three years in 21 people with SBMA. The reported r = 0.572 relates S1P change to **final** forced vital capacity (FVC, % predicted). A baseline difference, change over time or both could underlie this result. See the [source manifest](sources.tsv).

### First question

How much support is there for a positive association of **absolute S1P change with FVC change** in the measured sample? Second, does starting S1P forecast FVC change? These are different uses. My starting expectation is that the change association could be substantially weaker than the published final-level association. I would raise the priority of a replication if the sign is stable, the relationship is appreciable and no single observation or plausible alternative reading explains most of it.

### Checks before interpretation

- Infer denominators separately. Verify outcome scales, sign, units, colors and whether the same measurements plausibly enter all four panels. Do not assume equal sample sizes imply the same set of observations.
- Prefer covariance identities that require no choices among near-tied dots. Use the overlap and the aggregate diagnostics to measure ambiguity. Reconcile numerical results with the printed correlations, group moments and independent figure features. Flag any disagreement explicitly.
- If the graphics allow, evaluate rank dependence, omission of a single observation and sensitivity to baseline FVC and S1P. Check percentage versus absolute change in S1P and the influence of defining groups by a decline of more than three ALSFRS-R points. Evaluate auxiliary outcomes only as exploratory checks.
- Report aggregate quantities and reproducible extraction code without publishing individual records. Separate plot-reading assumptions, sampling error, multivariable selection and assay biology. If the data do not identify a result, give conditional bounds or the exact statistic to request.

Two concurrent changes do not prove forecasting, disease specificity, a treatment target or a surrogate endpoint. A confirmation needs an independent cohort and an assay plan that can detect blood-cell and sample-handling effects.
