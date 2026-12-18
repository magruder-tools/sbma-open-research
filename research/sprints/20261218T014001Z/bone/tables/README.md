# Does the impossible fatigue score belong to a neighboring measurement?

**B08c · 18 December 2026, 04:00 and 07:21–07:24 UTC · AI-assisted, preliminary.** This is a proposed explanation for a known inconsistency. It does not supply verified replacement values.

[Kawase et al., European Journal of Neurology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/) define their modified quantitative myasthenia gravis score (mQMG) as 0–15. The SBMA group in [Table 1, PDF p. 4](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/PMC12676183.1.pdf#page=4) has a mean of 18.0. A previous project review already noticed that contradiction. A separate presentation of the same cohort helps locate the problem.

[Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx) splits 109 patients into 20 with a fragility fracture history and 89 without. Recombining those groups produces a **three-row sequence** that matches the next main-table row each time.

| Measure in Supplementary Table 2 | Recombined mean ± SD | Where this pair appears in the SBMA column of Table 1 |
|---|---:|---|
| Tongue pressure | 17.98 ± 6.39 | mQMG, 18.0 ± 6.4 |
| mQMG | 5.83 ± 3.52 | Timed walk, 5.8 ± 3.5 |
| Timed walk, n = 102 | 4.17 ± 2.19 | Rise from bed, 4.2 ± 2.2, n = 102 |
| Rise from bed, n = 103 | 4.52 ± 3.73 | No compatible functional row |

The main tongue-pressure entry, 19.4 ± 6.3, likewise has no compatible functional row in the pooled supplement. The first three functional measures (ALSFRS-R, SBMAFRS and grip) match their own labels. Among all **49** pairs of functional rows, only those three and the three displaced rows have both compatible mean ranges and compatible SD ranges. This is a selected pattern. Neighboring numeric similarity alone would be weak evidence.

## A separate denominator clue

The cohort has 104 measured repeat lengths. If 108 of the 109 people had a timed walk, as the main table says, at least **103** should have both measures. Supplementary Table 3 reports **98** for this correlation. That would require at least five further exclusions. The supplementary subgroup total of 102 timed walks allows 97–102 jointly observed, including 98.

For mQMG the supplement does not specify a subgroup exception to the header sizes. Supplementary Table 3 reports 103 paired repeat measurements with mQMG. If one mQMG is missing, taking it from either subgroup still gives compatible mean and SD for the main timed-walk entry and now also its n of 108. The actual missingness and analytical exclusions remain unknown. The healthy-control column was not tested by this method.

## What else failed, and what did not?

Out of 17 baseline variables, five same-label means cannot agree under displayed sizes, conventional rounding and the same observations. In addition to the four functional measures, disease duration pools to 10.16 years in 108, incompatible with 9.7 in 108. In contrast, the initial concern about CAG length was premature. Although the displayed subgroup means give 48.26, their rounding ranges overlap the range for 48.2.

**Impact 5/10** for meta-analysis and benchmarking. High confidence in the displayed incompatibilities, moderate confidence in a row alignment issue. Different subsets, variable definitions, visits or analysis exports could also matter. Pause extraction of the disputed values. The smallest useful clarification is an aggregate variable-by-variable table of exact n, mean and SD for these same groups plus the treatment of missing values. No individual data are needed. This result does not invalidate the separate fracture counts or scans.

## Reproduction and status

We inspected the PMC PDF visually, the article XML and the Word supplement's table cells. The PMC open archive exposed version 1 at inspection. No linked correction was found in the inspected Crossref and PubMed records. Direct publisher HTML returned 403. Later corrections are possible. The initial discrepancy check at 04:00 preceded the proposed three-row test at 07:21. Both used already viewed summaries.

For group sizes n and m, the pooled mean is weighted by group sizes. Add the within-group sums of squares and **nm/(n+m) × (difference of means)²**, then divide by n+m−1 for the pooled sample variance. The script propagates half a displayed final digit in both directions for each input and target. Mean and SD ranges are separate compatibility checks. A pass does not prove common data. Group header sizes apply where no exception is printed.

Run `python3 -B src/aggregate.py` with Python 3.10+ and requests. It reads the two public files into memory, checks SHA-256 and writes aggregate calculations. Alternatively give paths for the XML and DOCX, in that order. PDF SHA-256 at inspection was `e42c9841c113367c6a28dccc25273bef224dbfc3a55cefd25d32f523eb0230a7`.

[Calculation](src/aggregate.py) · [Baseline labels](results/same_label.csv) · [All functional pairs](results/all_functional_pairs.csv) · [Paired-count constraints](results/paired_counts.csv) · [One-missing sensitivity](results/one_missing.csv)

[B08j · Repeat length, fracture counts and rank tests](repeat.md)
