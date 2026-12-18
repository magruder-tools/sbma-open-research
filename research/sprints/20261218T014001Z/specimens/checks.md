# P47–P49 · Conditional calculations and failure tests

AI-assisted preliminary research, 18 December 2026 UTC. [Decision and rerun](README.md) · [Study evidence](cohorts.md) · [Prospective checks](forecasts.md)

## P47C · Independent group tests

**04:18.** [Thesis summary](https://nagoya.repo.nii.ac.jp/record/18296/files/k10455_summary.pdf), PDF p. 2. If these are baseline group mean ± sample SD, the ordinary independent Welch test gives t = 1.8006, p = .07888, and the pooled test gives t = 1.7805, p = .07982. The most favorable rounding for |t| increases the difference and decreases both SDs by their respective half-unit tolerances. Even at this point, replacing the t distribution by its lighter-tailed normal limit leaves p ≥ .05678 for Welch and p ≥ .05963 for pooled. Neither reproduces p < .01. This does not establish which comparison was used. A rank test, other transformation, matched analysis, covariate model or different visit population may differ. [Calculation](thesis_check.csv) · [code](checks.py).

## P48 · UK Biobank as a population challenge

**04:12–04:15, replay 04:34.** This is a different question from the clinical comparison. Could a confirmed long AR repeat affect raw urine creatinine in men who were able to attend a population cohort?

[UK Biobank Showcase](https://biobank.ndph.ox.ac.uk/showcase/) instance 0 observations were inspected directly. The chemistry and phenotyping measures are contemporaneous at the level of the initial assessment, with no public carrier-level intersection here.

| Field | Baseline participants | Measure |
|---|---:|---|
| [30510](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=30510) | 483,765 | Enzymatic urine creatinine, μmol/L |
| [30700](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=30700) | 468,831 | Blood creatinine, μmol/L |
| [30720](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=30720) | 469,031 | Cystatin C, mg/L |
| [46](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=46) and [47](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=47) | 498,529 and 498,594 | Left and right grip, kg |
| [23101](https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=23101) | 491,772 | Whole body fat-free mass, kg |

[doi 10.1210/clinem/dgae302](https://pmc.ncbi.nlm.nih.gov/articles/PMC11570371/), Results, Table 1, Figure 2 and Discussion, reports 22 ≥38-repeat calls among 75,269 European-ancestry men by whole-genome sequencing and 46 among 181,107 men by exome sequencing. The two estimates overlap in 75,158 men. Their overall correlation of .95 cannot quantify agreement in the tail. The authors highlight weaker resolution for very long repeats with the shorter exome reads. Clinical diagnoses and onset status among calls are not established.

The [related Olink study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12095775/), methods and Table 1, includes 14,353 men with exome genotypes and baseline proteins. A simple random subset of that size from 181,107 men with 46 calls would have an expected 3.65 calls, central predictive quantiles 1 and 8 under a hypergeometric model. Sampling and exclusions could differ. The reported continuous association across the repeat distribution does not resolve a rare expansion-specific shift. No urine protein assay is implied by blood proteomics.

[doi 10.1038/s41467-024-54678-0](https://pmc.ncbi.nlm.nih.gov/articles/PMC11614882/), Methods, PheWAS analysis in the UK Biobank, and [Supplementary Data 1–7](https://pmc-oa-opendata.s3.amazonaws.com/PMC11614882.1/41467_2024_54678_MOESM3_ESM.xlsx), Data S2 rows 30022, 30039 and 30041, list 163,955, 160,958 and 161,052 participants with the respective chemistry fields among 168,554. The minimum common count is 148,857 by inclusion–exclusion. This study averages repeated continuous fields. Even under a common sampled population, the lower bound for all measurements specifically among AR expansion carriers is zero. Data S4 rows 15, 39 and 136 give the three reported exonic AR GCA results, all involving hair or puberty traits. Selective results for a continuous mean genotype do not imply an absent carrier effect. No genotype access was requested.

A separate [18 November 2026 preprint](https://www.researchsquare.com/article/rs-11478873/v1), Methods pp. 4–5, [supplementary workbook](https://assets-eu.researchsquare.com/files/rs-11478873/v1/86e14272f521337ea2ca7ec3.xlsx), S2 row 3 lists 107 sex-combined calls with an AR threshold of 40. S7 uses 106 in 84 ICD-10 comparisons. S3 row 16 explicitly flags a separate, nonconcordant classifier pass with 3,670 supported calls among 60,500. The 6.1% rate cannot be applied to the 107. Reconcile allele counting, ploidy, call support and carrier-level linkage within an approved setting before deciding whether a population analysis is feasible. There were no raw urine creatinine summaries by confirmed male expansion in these sources. [UKB sensitivity](UKB_sensitivity.csv).

## P49A and P49B · An independent example of normalization

**04:20–04:21, replay 04:34.** [Sheffield BMJ Neurology Open report](https://pmc.ncbi.nlm.nih.gov/articles/PMC12374632/), Statistical analysis, Table 1, Figures 1 and 3, longitudinal comparison and [supplementary Figure 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12374632.1/bmjno-7-2-s001.pdf). The paper gives urinary creatinine means of 1.00 ± .52 at first visit and .95 ± .41 at second visit in ALS, and .94 ± .48 in controls. Methods use mg/mL. Osmolality means were 521.76, 553.54 and 471.72 mOsm/kg. The 24 second visits are a subset of the 97. Subtracting the two creatinine means would not estimate paired change. The groups also differ in sex and age. The post-filter ALS mean divided by the control mean, 1.06, cannot be transported as a comparison against SBMA.

In the 24-person repeated-visit analysis over 2–13 months, Wilcoxon signed-rank p was .218 for raw p75ECD, .011 with urine creatinine normalization and .332 with osmolality normalization. The reported median ratios of visit 2 to visit 1 are about 1.03, 1.28 and 1.10, respectively. These are ratios of marginal medians, not within-person ratios. No test comparing normalization methods was reported here. A difference among nominal p-values alone does not identify a denominator artifact. Between-group results at baseline were directionally positive under all three approaches. The printed creatinine–osmolality correlation has a negative sign beside a positive interval, and concentration units vary across passages. The article should not be used for cross-assay concentration conversion without clarification.

**Group size checks.** The first-visit raw U = 883 with 97 versus 27 gives a two-sided exact, tie-free p = .00936. Using 28 controls yields .004545, compatible with the reported .0045 at four decimal places. The [exact tail](ALS_U_check.csv) uses the coefficients through degree 883 of the polynomial

```text
product over j = 1..n of (1 - q^(m+j)) / (1 - q^j).
```

The two-sided tail doubles the sum of those coefficients divided by the number of label arrangements. This is a conditional comparison with no tie information. Alternative software, ties, rounding and changing samples can affect it. The raw and normalized control age correlations in supplementary Figure 1 separately favor 28 under a t conversion and a Fisher approximation. The article's sex-specific comparison totals 126, different from Table 1's 124. Retain the printed counts and seek an outcome-specific inclusion table.

The [Spearman sensitivity check](ALS_r_check.csv) scans n from 8 to 140 under the illustrative test statistic r√((n−2)/(1−r²)) and a Fisher interval with standard error √(1.06/(n−3)). It intersects the rounding intervals for r, p and both endpoints on the common r scale. The compatible progression counts are 88 raw, 87 normalized to creatinine and 86 to osmolality, quite different from 24 repeat urine visits. These are conditional checks. Clinical follow-up or disease history can support progression estimates for more people than have repeat urine samples.

## P49C and P49D · Inventory overlap

**04:25.** Inspect the [August 2025 table](https://create.rarediseasesnetwork.org/sites/default/files/CReATe_Biorepository_Summary_Aug_2025.jpg) and [repository listing](https://create.rarediseasesnetwork.org/biorepository). The eight totals across diagnosis and visit cells were checked manually and arithmetically. Treating dashes as zero reproduces all eight, including urine 3,770 person-visits and serum 3,871 person-visits. The first two ALS including ALS-FTD columns give 837 and 676 urine, 847 and 698 serum, 605 and 495 plasma. These are visits and matrices from overlapping populations.

For k marginal sets of sizes aᵢ in a common universe of at most M people, the overlap is at least max(0, Σaᵢ − (k−1)M) and at most min aᵢ. This follows by bounding the union of the missing sets. Each person must occur at most once per matrix and visit in the relevant universe. The combined inventory spans [PGB](https://clinicaltrials.gov/study/NCT02327845), [PGB2](https://clinicaltrials.gov/study/NCT04875416) and [TRIAL READY](https://clinicaltrials.gov/study/NCT03912987), registry enrollments 708 actual, 217 actual and 610 **estimated**. PGB1's 2024 paper reports 705 enrolled including 472 ALS, with 203 in its trial-like subset. Use no enrollment number as an exact frozen roster.

The three registry counts sum to 1,535 as a scenario. The visit 1 maxima in the five other categories are 28 PMA, 63 PLS, 176 HSP, 28 other diagnoses and 126 controls. Disjoint categories imply at least 421 non-ALS, so a hypothetical universe of ≤1,535 caps the ALS group at 1,114. Under those assumptions:

* Visit 1 urine and serum have at least 570 in common. The corresponding lower bound for urine, serum and plasma is 61. Requiring both urine and serum at both visits gives zero as the lower bound.
* With a hypothetical 1,535 ceiling but no credit for the other categories, the one-visit urine–serum lower bound is 149. That bound reaches 99 as long as the ALS universe is at most 1,585.
* The table alone, with no cap, permits zero matched records. Its visit counts cannot establish the number of eligible men, independent donors, volumes or current consent status. Cohort switching, shared donors or different dates could invalidate a scenario.

[Scenario calculations](overlap_scenarios.csv) · [code](design.py). The direct analysis in P49E is stronger evidence of historic pairing.

## P49E · What can the marginal summaries identify?

**04:26–04:28.** [CReATe PGB1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11415817/), Tables 1 and 2, [mmc2.docx](https://pmc-oa-opendata.s3.amazonaws.com/PMC11415817.1/mmc2.docx) eTables 1 and 2. [Transcribed input](moment_inputs.csv) · [bounds](moment_bounds.csv) · [code](moments.py).

Let b be the number of men among 160 urinary results. In hundredths of ng/mg creatinine, nearest-cent rounding gives the necessary inequality

```text
|160 × 554 − (160 − b) × 534 − b × 568| ≤ 160
```

because the overall and pooled subgroup rounding errors can sum to at most one cent. This permits b = 90 to 98. For b = 99 the smallest weighted mean would be 5.545375, only .000375 above the allowable overall mean. Unusual rounding or different subsets can matter.

The full check intersects the subgroup and overall mean intervals for the first subgroup mean x, the second x + d, and the pooled x + bd/n. For fixed d all are linear inequalities in x. Every lower limit must be at or below every upper limit. This identifies the possible d interval. For a = n − b, the pooled sample variance obeys

```text
(n−1)s² = (a−1)s₁² + (b−1)s₂² + ab d²/n.
```

Taking extrema over allowable d² and rounded subgroup SDs checks whether the resulting interval intersects the printed pooled variance. The script uses exact rational endpoints and includes both rounding boundaries. It tests necessary group-moment conditions, without claiming compatibility with all quartiles, ranges, missingness mechanisms or raw records.

With ordinary sample SD, all seven full-panel serum results partitioned by sex and separately by C9 expansion status pass at the known counts of 112 men and 20 C9-positive participants. These are 14 arithmetic controls on the same rounded table. They do not identify the urinary subgroup uniquely. Replacing sample SD by population SD fails serum NfL by sex and pNfH by both splits. The primary sex bound is unchanged by ignoring SD. Doubling the rounding tolerance expands it to 85–103 and quadrupling it to 76–112. The stricter 90–98 is a sensitivity result, not a registry count.

## P49F and P49G · Errors, yield and selection

**04:28–04:30.** [Specificity thresholds](specificity_targets.csv) · [Power](specificity_power.csv) · [Yield](yield_sensitivity.csv) · [AUC stress test](selection_sensitivity.csv) · [Operating points](missing_operating_points.csv) · [Code](design.py).

At a **fixed** validation cutoff, let e be the observed false positive count among n independent ALS controls. The lower specificity bound is the α quantile of Beta(n−e, e+1) for e < n. Equivalently the binomial lower tail through e at 5% error probability must be ≤ α to exclude specificity below 95%. The design enumerates n for α = .05 and .05/8. For each assumed true specificity, power is the probability of an error count at most the largest passing e. This differs from choosing a new cutoff in the validation sample. Here the candidate tests and direction must be prespecified.

The yield calculation assumes independent availability at illustrative fixed rates, such as 160/203 from the published p75ECD results. For example 166 attempts at that rate give about a 91.6% chance to obtain at least 124 usable observations. At 50% yield the corresponding minimum is 268. These calculations do not model site clustering or dependence between an assay failure and disease biology. Reporting only successfully tested specimens can bias the result even with sufficient n.

For the [P43 grid](../titin/results/area.csv), 3,368 of 3,450 pair equivalents are concordant. For q additional unobserved results distributed arbitrarily between groups, let T be the maximum of (69+d)(50+q−d) over 0≤d≤q. The worst and best complete AUC are bounded by 3368/T and 1−82/T when all new pairs can be made discordant or concordant. The additional Sheffield rows repeat this calculation using each reported U as discordant pair equivalents and the two plausible control counts, without assuming that the same individuals entered each endpoint. The excluded readings are hypothetical additions, with no attempt to infer the actual group allocation of any loss.

At target specificity s and c additional ALS controls, allow k = floor((50+c)(1−s)) false positives. In the worst placement of c added high-scoring ALS controls, use the original grid at k−c false positives, or zero true positives if k<c. In the best placement, use the original grid at k and credit all extra SBMA cases as detected. This varies the threshold along the ranking. It tests what is achievable under a specificity constraint, not the prospective performance of any one concentration threshold. A predeclared indeterminate pathway and explicit reporting of all attempted specimens would make this sensitivity transparent.
