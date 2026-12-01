# Urinary oxidative-stress biomarker evidence audit

SBMA Open Research · aggregate human observational evidence · 1 December 2026

## ME-09 — A urinary oxidative-stress marker's group trend does not establish individual progression tracking

**Status: exploratory aggregate biomarker evidence audit; reported association and multiplicity sensitivity recalculated, prognostic performance and ratio interpretation unresolved.**

Mano et al. (2012) compared urinary 8-hydroxydeoxyguanosine (8-OHdG), a marker of oxidative DNA damage, in 33 genetically confirmed adults with SBMA and 32 comparison participants. Thirty of the 33 SBMA participants completed the longitudinal assessments at baseline and 6, 12, 18 and 24 months; three withdrew because regular hospital visits were difficult. We retrieved the primary article in full from the Japanese Ministry of Health research-grant archive. Earlier project work had recorded an exploratory baseline–walking association from this study without the complete visit denominators. This analysis separates the cross-sectional, group-trend, baseline-to-future-change and concurrent-change evidence.

### Results of the new audit

The paper reports an elevated urinary 8-OHdG/creatinine ratio in SBMA and associations with contemporaneous motor function. The longitudinal complete-case cohort also showed a higher group-mean ratio at the last visit: 11.6 to 17.5 ng per mg creatinine (Table 3). That is a 50.9% difference between the two rounded group means, not a mean percentage change per person. The intervening group means were 16.9, 16.5 and 18.8, so the trajectory was not monotonic.

However, Table 5 evaluates whether a baseline marker level or its change correlates with the subsequent or concurrent percentage change in five clinical outcomes. For walking distance (6-minute walk test), its reported coefficients and nominal two-sided P-values are:

| Biomarker summary | Target: 0–24-month walking change | Printed P | Approximate 95% marginal Fisher interval for r |
| --- | ---: | ---: | --- |
| Baseline ratio | −0.376 | 0.040 | −0.648 to −0.018 |
| Change from baseline to month 6 | +0.102 | 0.591 | −0.268 to +0.446 |
| Change from baseline to month 24 | +0.037 | 0.847 | −0.328 to +0.392 |

All three use the reported n=30. The only nominal P<0.05 among the five baseline-to-future-change tests is the walking result. The Methods section gives two significance criteria, P<0.05 and r>0.4 (we interpret the latter charitably as a coefficient magnitude, since the authors call several inverse associations significant). Even under that interpretation, |−0.376| is below the stated 0.4 threshold. This is a source-level interpretation discrepancy, not evidence that any underlying measurement is erroneous. The printed r and P are compatible with an ordinary Pearson test allowing reporting precision; the unadjusted marginal interval above is not multiplicity-adjusted.

Using the published P-values, an illustrative Bonferroni sensitivity across the five baseline-to-future-change outcomes yields 0.20 for the walking association; across all 15 Table 5 correlations it yields 0.60. No Table 5 association passes either applicable familywise threshold. These are analyst-defined sensitivity families, not a correction claimed or specified by the authors. The overlapping clinical outcomes need not be independent for Bonferroni to control familywise error under its usual assumptions. Conversely, the result does not establish that the observed association is absent or spurious. A prespecified single primary prognostic association would require a different interpretation.

Of the ten correlations between early or full-period biomarker change and 24-month clinical outcome change, none has even nominal P<0.05. In particular, the concurrent walking-change point correlation is near zero, but its approximate interval is too broad to exclude associations of potential interest. Fisher intervals use the usual independent-person/bivariate-normal approximation, not a repeated-measures comparison across these estimates; they cannot test whether two correlations sharing outcomes differ. No individual-level records, covariate-adjusted prediction, out-of-sample discrimination or longitudinal calibration were reproduced here.

### What the marker measures and what it does not establish

The reported biomarker is urinary 8-OHdG normalized by urinary creatinine. The ratio is intended to account for urine concentration. Its numerator is not separately identifiable from its denominator in Table 3 and Table 5. In a muscle-wasting disorder, changing creatinine handling or excretion is a relevant additional interpretation concern; the reported aggregates cannot quantify its contribution or establish how the unnormalized 8-OHdG component changed. Serum creatinine evidence elsewhere in the project cannot be substituted for this study's urinary measurements.

A group-level endpoint change, a same-visit severity correlation, a prospective association and a person's biomarker change accompanying clinical change answer different questions. The existing human evidence is compatible with an exploratory oxidative-stress-related marker and an unadjusted baseline walking association. It does not establish a disease-specific mechanism, independently validated prediction, individual progression tracking, or surrogacy for clinical benefit. Selection of ambulatory adults and complete follow-up cases also limits generalization; visit difficulty may relate to health or disability.

### Reproduction and source locators

Run:

```sh
python reproduce.py
```

- `table3_urinary_ratio.csv`: reported means, SDs, sample size and visits, Table 3, printed page 695 / archive PDF page 5.
- `table5_reported.csv`: published P-values for all 15 correlations and the three walking coefficients used in this audit, Table 5, printed page 696 / PDF page 6.
- `multiplicity_summary.csv`: family counts and Bonferroni sensitivity based on rounded P-values.
- `walking_correlations.csv`: approximate Fisher intervals, descriptive r² and the two-criterion check.
- `urinary_mean_profile.csv`: descriptive percentage differences of group means and differences between adjacent group means.

Article Methods and sampling/completion information: printed page 693 / PDF page 3. Baseline results: printed page 694 / PDF page 4. Table 5 interpretation and caveats: printed page 696 / PDF page 6. The extraction contains an ambiguous non-walking correlation coefficient; since the original cell has not been independently verified visually, it is not used or silently corrected. The multiplicity calculations use the reported P-values only; the coefficient intervals and threshold checks use the three unambiguously reported walking coefficients.

Sources: [Mano et al., Muscle & Nerve 46:692–697 (2012), DOI](https://doi.org/10.1002/mus.23413), [PMID 22941760](https://pubmed.ncbi.nlm.nih.gov/22941760/), [full primary article hosted by Japanese MHLW Health Labour Sciences Research Grants archive](https://mhlw-grants.niph.go.jp/system/files/2012/123151/201231113A/201231113A0006.pdf#page=2), [Table 3, PDF page 5](https://mhlw-grants.niph.go.jp/system/files/2012/123151/201231113A/201231113A0006.pdf#page=5), [Table 5, PDF page 6](https://mhlw-grants.niph.go.jp/system/files/2012/123151/201231113A/201231113A0006.pdf#page=6).
