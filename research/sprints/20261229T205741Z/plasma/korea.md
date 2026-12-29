# Do eight proposed plasma markers transfer across studies?

**29 December 2026 · [Plan](plan.md) · [All readable labels](choi.csv) · [Site data](results/site_checks.csv)**

**Afamin (AFM) warrants a conditional follow-up.** It was higher in the Korean study and in the NIH male-only group. At UCL the estimate was close to zero. The practical question is whether collection conditions, metabolic phenotype or another cohort difference accounts for the discrepancy. Selecting a diagnostic panel from these results would be premature.

[Choi et al.](https://doi.org/10.1186/s40478-026-02377-w) used mass spectrometry in 42 men with SBMA and 58 healthy controls. The groups differed in age (57.4 vs 67.4 years) and sex (0 vs 42 women). Their text highlights five SBMA-predominant proteins and three shared with ALS. We compared direction with [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), who used Olink. The two male case–control results below are **log₂ differences** with unadjusted two-sided P in parentheses.

| Protein | Korean direction vs controls | NIH | UCL |
|---|---|---:|---:|
| AFM | Higher | +.460 (.000016) | +.030 (.670) |
| FETUB | Higher | +.208 (.101) | +.016 (.930) |
| IGFBP2 | Lower | +.120 (.676) | +.046 (.867) |
| CFHR5 | Lower | −.051 (.689) | −.292 (.091) |
| FBLN1 | Lower | No exact row | No exact row |
| CRTAC1 | Lower, shared | −.248 (.027) | −.090 (.552) |
| COMP | Lower, shared | +.025 (.871) | +.012 (.948) |
| F13B | Lower, shared | +.211 (.053) | −.047 (.653) |

AFM alone passed the planned same-sign P < .05/8 check at either site. Even including both sites in the correction gives the same result. The NIH full-panel adjusted P is .000973. Detection was 90% at NIH and 100% at UCL. NIH minus UCL was +.430 log₂ (approximate 95% interval +.206 to +.655) using independent estimates and a Welch-style reference. This has the largest standardized discrepancy of the 21 shared Korean rows. Across all 2,923 shared assays, **101** have an absolute standardized difference at least this large. A model-dependent discrepancy motivates checking site, specimen, timing and handling. It does not identify the reason. [Calculation](results/differences.csv) · [Panel context](results/panel_context.csv)

## What could liver fat explain?

The 2024 NIH samples are from a liver study. [Kurdiova et al.](https://doi.org/10.3389/fendo.2021.670425) reported higher serum afamin with greater hepatic lipid in a separate metabolic study. In [Guber et al. Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/#T2) group B, mean liver-dome fat was 17% (SD 14) in 14 men with SBMA and 3% (SD 3) in 14 male controls. The protein cohort has **15 and 15**. The individual overlap, matrix and raw measurements are unresolved. We use the smaller study’s moments only to ask how big an imbalance would be needed.

Under the [simple NIH model](../../20261218T014001Z/protein-age/), the AFM difference is 1.903 pooled within-arm SDs. One additional covariate with a common linear slope could erase it only if the covariate gap is at least 1.903 of its own within-arm SDs. The slope can remove at most the standardized gap times the within-group correlation, whose absolute value cannot exceed one. The liver-fat contrast above is 1.383, or at most 1.546 allowing rounding. Even that last example leaves at least +.086 log₂. HOMA-IR gives a smaller bound on confounding. The sign is bounded in these hypothetical samples. The adjusted significance need not survive. Multiple variables, log transformation of liver fat, cohort selection, different slopes and missingness could give different answers. [Sensitivity table](results/afamin_sensitivity.csv)

## Reconcile the evidence before combining it

* Korean Fig. 3B yields **38 legible rows** (11 up and 27 down), versus 39 in the text (11 up and 28 down). We retain 39 for screen-wide multiplicity. We cannot name the missing comparison. The 18 blue and three purple labels agree with Table 2. The five named predominant markers each show a colored direct SBMA-versus-ALS cell. White is recorded as white. Neither the exact P value nor a null result is inferred from a color. [Raw figure](https://pmc-oa-opendata.s3.amazonaws.com/PMC13637129.1/PMC13637129.1.pdf#page=8) · [Center-color checks](results/color_check.csv)
* Of the 38 legible rows, **21** match protein rows at both sites. An NIH clinical lab for IGF1 is excluded. Nine agree with Korea at NIH, 12 at UCL, and eight at both. Three have same-direction P < .05 at NIH and none at UCL. NIH C3 has 0% above detection. Requiring at least 80% detected at each site leaves 15 common labels and seven directional matches at both. Small estimates and differences in assay targets limit interpretation. [All thresholds](results/transfer.csv)
* A male-only case group can create or obscure apparent differences. In [Koprulu et al. Supplementary Data 2](https://doi.org/10.1038/s41467-025-59034-4), 11/21 UK Biobank Olink population sex effects had the Korean direction, falling to 8/21 with additional covariates. For Fenland aptamers, 12/31 matched, 18 opposed and one was mixed across reagents. In both platforms FETUB was lower in males, opposite to the Korean signal, and CRTAC1 was lower, in the same direction. Sex composition alone is an incomplete explanation. Sex effects need not transfer to older Korean participants. Neither population is a substitute SBMA control group. [Reference coefficients](results/sex_assays.csv) · [By gene](results/sex_check.csv)
* Choi’s external UK Biobank comparison uses the broader motor neuron disease category. GnPC contains ALS comparisons. We did not count either as an independent SBMA replication. Discovery imputation and the use of nominal .05 for the Korean group contrasts matter. Identification error control at the peptide level does not correct the family of clinical contrasts.

A low-cost request to both teams would be a one-visit-per-person comparison of AFM and FETUB with age-matched men, specimen type, fasting and storage details, and estimates before and after accounting for liver fat and insulin resistance. Metabolic differences could be part of disease biology. Report both estimands.
