# Two reproducibility questions in published SBMA clinical evidence

> [!IMPORTANT]
> **CO-01 · 17 December 2026**
>
> Treat 232 as total enrollment. The [reported fatigue percentage](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa#page=6) does not by itself establish the item denominator. The paper describes Fisher exact tests and adjustment for multiple comparisons. We assumed a binary comparison and the probability-ordered two-sided convention. The [reconstruction](prism_fatigue_check.py) requires confirmation of the actual counts, outcome, tail definition and multiplicity procedure. [Review note](../review-notes.md#co-01)

SBMA Open Research | research snapshot v0.1.0 | 30 November 2026

## Summary

Two independent questions arise from existing clinical research on spinal and bulbar muscular atrophy (SBMA). A statistical check of two fatigue comparisons in the PRISM-SBMA survey identifies a discrepancy conditional on the published subgroup sizes, prevalence percentages, and stated statistical method. Separately, a comparison of the original randomized leuprorelin trial and a later Japanese regulatory study shows that the early-disease swallowing signal is substantially less consistent across studies than the first trial alone suggested.

The work uses published aggregate data and public regulatory documents. It is a preliminary, AI-assisted secondary analysis intended to invite scientific verification. No new participants were recruited, and no patient-level files are distributed. The findings have not been independently peer reviewed and should not be used to decide individual treatment.

## 1. Fatigue subgroup statistics in PRISM-SBMA

Alqahtani et al. reported fatigue in 96.5% of 232 survey respondents. That overall estimate is outside the scope of this check. We examined the two fatigue comparisons shown in Table 3, where the reported analysis method includes Fisher exact tests and adjustment for multiple comparisons.

### Method

For each group, treat the printed response count as an upper bound on the actual number contributing to a given fatigue percentage. Exhaustively enumerate all integer numerator/denominator combinations that round to the printed percentage to one decimal place. For each feasible pair of proportions, calculate the conventional two-sided Fisher exact p-value using the fixed-margin hypergeometric distribution. Repeat allowing either rounding or truncation. The implementation uses exact rational probabilities and integer combinations. It uses no individual-level data or assumptions about specific participants.

### Results

| Comparison | Group sizes (ceilings) | Printed prevalences | Printed p | Feasible tables (rounding) | Range of two-sided Fisher p |
| --- | ---: | ---: | ---: | ---: | ---: |
| Disease duration >18.5 vs ≤18.5 years | 96, 133 | 94.7%, 98.4% | 0.02 | 84 | 0.13509–0.55664 |
| CAG repeats >43 vs ≤43 | 96, 32 | 97.8%, 90.6% | 0.01 | 7 | 0.10559–0.30161 |

The lower bounds remain 0.12912 and 0.10134 when either rounding or truncation is permitted. Standard Benjamini–Hochberg adjusted p-values cannot be smaller than their corresponding unadjusted p-values. The printed values therefore cannot be reproduced by the specified reconstruction under these assumptions.

The direction of the duration comparison as displayed in Table 3 also differs from the abstract's description. The methods and reported cutoff warrant clarification regarding the definition of duration used in this analysis.

### Interpretation

This is a conditional reproducibility question, not a finding of misconduct or proof that the authors' analysis is erroneous. The original authors may have used a different outcome definition, denominator, statistical grouping, or calculation not apparent in the table. The analysis does not change the reported high prevalence of fatigue or establish that fatigue is unrelated to these factors.

The most useful clarification would be the four cell counts, precise subgroup definitions, test and adjustment used for each of the two comparisons. Aggregate results would suffice. The independently written script in this release reproduces the same numerical ranges as the project's previous computational checks.

### Primary source

Alqahtani A et al. Patient-Reported Impact of Symptoms in Spinal and Bulbar Muscular Atrophy. *Neurology: Clinical Practice*. 2023;13:e200213. [DOI 10.1212/CPJ.0000000000200213](https://doi.org/10.1212/CPJ.0000000000200213). [Full-text PDF](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa), methods on printed page 3 and Table 3 on printed page 6.

## 2. Early-disease leuprorelin swallowing results across trials

The 2010 JASMITT publication reported a favorable result in a predefined subgroup with disease duration under ten years. We examined the later JASMITT-11DB study summary held by Japan's Pharmaceuticals and Medical Devices Agency (PMDA), focusing on participants with weakness onset less than ten years previously and no previous luteinizing-hormone-releasing hormone agonist exposure. The clinical measure was the change in the percentage of barium remaining in the throat after the initial swallow.

| Source | Population and result | Treatment-minus-placebo difference (percentage points) | Interval | Reported p |
| --- | --- | ---: | --- | ---: |
| JASMITT-06DB, 2010 publication | Disease duration under 10 years | -9.8 | 95% CI -17.1 to -2.5 | .009 |
| JASMITT-11DB, regulatory study summary | Weakness onset under 10 years, no prior agonist exposure; 35 treatment, 33 placebo | -0.03 | 90% CI -4.06 to 3.99 | .989 |

The later study's adjusted changes within the treatment and placebo groups were approximately -6.97 and -6.93 percentage points, respectively. The -0.03 point between-group estimate comes from the authors' fitted model rather than subtracting the rounded arm values.

### Interpretation

The two sources provide materially different evidence for a favorable treatment effect within ten years of weakness or disease onset. The later estimate is close to zero and its interval excludes the earlier point estimate. That comparison is descriptive. Differences in eligibility, baseline swallowing severity, study methods, subgroup definitions and confidence levels prevent treating these results as directly interchangeable or as a formal test of heterogeneity.

The evidence weakens confidence in duration alone as a reliable selector for response on this specific swallowing measure. It does not establish whether leuprorelin affects other outcomes, whether any patient subgroup benefits, or whether it prevents pneumonia or choking. It is not a reassessment of all efficacy and safety evidence or Japan's regulatory decision.

A useful next contribution would be a cross-study analysis using comparable definitions, examining baseline swallowing severity and disease duration as treatment-effect modifiers. It would require the investigators' analyses or appropriately authorized data.

### Primary sources

- Katsuno M et al. Efficacy and safety of leuprorelin in patients with spinal and bulbar muscular atrophy (JASMITT study). *Lancet Neurology*. 2010;9:875–884. [DOI 10.1016/S1474-4422(10)70182-4](https://doi.org/10.1016/S1474-4422(10)70182-4). [PubMed abstract](https://pubmed.ncbi.nlm.nih.gov/20691641/).
- PMDA regulatory dossier, JASMITT-11DB study summary, printed page 66, subgroup of previously untreated participants with weakness onset under ten years. [Original Japanese document](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf). Results are reported as the study summary's model estimates. No source document is redistributed in this package.

## Reproducibility and scope

Run `python prism_fatigue_check.py` in this directory to regenerate `prism_fatigue_results.csv`. The script requires only the Python standard library. The leuprorelin comparison is a source-level extraction and reconciliation documented above; the table is provided as `leuprorelin_source_comparison.csv`. No new comparative clinical estimate is computed from individual data. Verification of the original fatigue counts and an appropriately aligned cross-study leuprorelin analysis remain open.

AI assistance: generative AI was used substantially for source discovery, extraction, drafting, and independent computational checks. Independent implementations agreeing on the same aggregate inputs establish computational agreement. External human verification remains outstanding. This is a research discussion and does not constitute individual medical guidance.
