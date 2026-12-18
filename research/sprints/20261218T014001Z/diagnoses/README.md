# How to read 84 hospital diagnosis comparisons for AR repeat calls

**G11a–b · 18 December 2026, 08:02–08:07 UTC · AI-assisted, preliminary.** Post hoc reanalysis of a 2026 preprint using **one UK Biobank release**. A counted AR call is an algorithmic classification. It cannot establish a diagnosis of spinal and bulbar muscular atrophy (SBMA).

**A five-case rule can generate a long list pointing in one direction.** Of 84 eligible comparisons, 79 published adjusted odds ratios exceed one. Computing crude comparisons from the complete-case counts gives 70 upward. **For 43 of the 84 diagnoses, any crude comparison meeting the entry criterion has to point upward.** The authors report no AR association meeting their within-locus false discovery rate criterion. A researcher choosing targets should ask for estimates on a small list defined before looking at the carrier case counts, including the unreported cells.

## G11a · Who contributes?

We inspected [Cooper-Knock et al., Research Square v1, 18 November 2026](https://doi.org/10.21203/rs.3.rs-11478873/v1), [PDF pp. 4–5](https://assets-eu.researchsquare.com/files/rs-11478873/v1/covered.pdf#page=4), and the [public workbook](https://assets-eu.researchsquare.com/files/rs-11478873/v1/86e14272f521337ea2ca7ec3.xlsx). These labels recur in several analyses and cannot be freely interchanged.

| Source | What it counts |
|---|---|
| S1 | 489,727 in the wider sample, 484,561 after excluding 5,166 missing ancestry components and genetic sex |
| S2 row 3 | 107 threshold calls, ≥40 for AR |
| S7 rows 2–85 | 106 carriers, common cohort column of 484,561, 84 hospital codes |
| S8b row 5 | 484,215 genotyped at AR. All 106 are in the two-allele column. The note says one allele was called for X. FMR1 and ARX have the same reporting convention. |
| S3 row 16 | A different classifier run. 3,670 supported out of 60,500. The table explicitly flags the mismatch. |

The difference of 346 between S8b and S7 motivates checking how absent genotypes entered each model. The S3 success fraction cannot estimate the reliability of 107 calls. S8b does not demonstrate biological two-copy expansions. The S7 rows include both **N40** (row 11, [prostatic hyperplasia](https://classbrowser.nhs.uk/ICD-10-5TH-Edition/vol1/block-n40-n51.htm)) and **Z370** (row 53, [outcome of delivery, maternal record](https://classbrowser.nhs.uk/ICD-10-5TH-Edition/vol1/block-z30-z39.htm)). This supports a mixed population. These codes do not measure genetic sex, determine the male denominator, or validate a repeat call.

An earlier screening of this workbook had located the inconsistent call counts. Before checking S7 diagnosis identities we predicted both kinds of codes would be present. [G01–G04](../biobank/) document a separate UK Biobank analysis with different filters. The cohorts can overlap.

**Impact 5/10** for genetic epidemiologists. High confidence in the spreadsheet counts. Low confidence about true expansion status. Potential 7/10 if orthogonal sizing and sex-specific denominators on the same samples permit calibrated comparisons.

## G11b · The gate and the apparent direction

The authors used Firth logistic regression adjusting for age, sex and ten genetic principal components. The gate requires at least five carrier cases. S7 distinguishes the exact column G from the complete-case column H. Across all genes, 85 rows have only four in H. We explicitly reapply the gate to H. All AR rows survive, 82 of the 84 counts agree across G and H, and 26 are exactly five in H.

The following calculation asks a deliberately simpler question. Suppose 106 people were drawn uniformly without replacement from the 484,561 in S7. Treat column E as the case count K in that frame. The number X of cases in the draw is hypergeometric, and the expected count is 106K/484,561. When that expectation is below five, **X ≥ 5 forces crude enrichment**. Adjustment can change either magnitude or direction.

| Rows | Crude ratios above one | Published adjusted odds ratios above one |
|---|---:|---:|
| Expected count <5 | 43 of 43 | 43 of 43 |
| Expected count ≥5 | 27 of 41 | 36 of 41 |
| Total | 70 of 84 | 79 of 84 |

All nine direction changes go upward with adjustment. This may reflect covariates or penalization. A crude analysis does not adjudicate which fitted associations are credible. Benjamini–Hochberg on the printed model p-values gives a minimum adjusted value of .10318, consistent with the printed .103.

### How surprising are counts *above* five?

The table compares a crude upper tail with the upper tail conditional on the code qualifying, P(X ≥ x) / P(X ≥ 5). At five cases, every eligible outcome is at least that extreme, so the second quantity must equal one. The adjusted ORs are the preprint’s estimates. These one-sided descriptive tails have no multiplicity adjustment and use a different model.

| S7 row and ICD-10 code | Complete carrier cases | Random-draw mean | Adjusted OR | Crude tail | Given ≥5 |
|---|---:|---:|---:|---:|---:|
| 2 · R42 dizziness | 8 | 2.83 | 3.33 | .0077 | .0497 |
| 5 · I951 orthostatic hypotension | 5 | 1.57 | 4.48 | .0212 | 1 |
| 8 · N390 urinary infection | 13 | 6.66 | 2.35 | .0158 | .0197 |
| 12 · R32 incontinence | 5 | 1.74 | 3.41 | .0308 | 1 |
| 25 · R13 swallowing difficulty | 7 | 3.78 | 2.11 | .0854 | .2606 |
| 57 · M819 osteoporosis | 5 | 3.40 | 1.47 | .2532 | 1 |

Across all 84, 15 crude tails are below .05 before conditioning and six afterward. The smallest conditional tail is .0172. Conditioning on one row does not account for searching the whole table or selecting an interesting symptom after seeing it. The calculations do not estimate SBMA penetrance or establish an absence of symptoms.

### A reference built from other loci

All **4,225 distinct code margins** in S7 occur even if all AR rows are omitted. Each code has a single case count across loci. Summing probabilities of entry under the random-draw model yields **65.07** expected qualifying codes, including **49.46** expected positive crude contrasts. Their ratio is 76%. This is a ratio of expectations, not a binomial success rate. On just the observed 84 rows, summing *each code’s own* conditional probability of crude enrichment gives 66.67, close to 70. It does not condition jointly on the entire selected code set.

This calculation needs no independence to sum fixed marginal expectations. The list itself came from the same resource. Carrier groups may overlap and ICD codes from one patient are strongly dependent. S1 describes a wider set of diagnoses. Age, sex, ancestry, selection for UK Biobank, access to care, record density and the call filters can all violate exchangeability. **There are also more qualifying codes than the simple baseline predicts.** That question is separate from direction among qualifying codes.

**Impact 5/10** for evidence synthesis and choosing prespecified clinical phenotypes. High confidence in the direction constraint and count arithmetic. Low confidence in crude exchangeability. Potential 7/10 with genotype validation and a prespecified analysis retaining zero-to-four counts internally, calibrated against sex, age, ancestry and encounter history. The positive-sign skew was seen first. The mechanical explanation was predicted before quantifying it.

## Reproduction

Run `python -B src/gate.py` from this directory, optionally appending a path to the original XLSX file. Tested with Python 3.12, requests 2.34.2, openpyxl 3.1.5, pandas 2.2.3, NumPy 2.5.5 and SciPy 1.17.0. [Input validation](src/data.py) checks SHA-256 and relevant workbook identities. [Calculations](src/gate.py) cross-check every selected tail against integer combinatorial sums. [Aggregate outputs](results/direction.csv) · [Selected contrasts and row locators](results/contrasts.csv). No biological samples, personal data, linked records or source files are distributed. Analyses are our own, based on the cited v1 aggregate supplement (article licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).

[Case volume, equal-size comparisons and reporting opportunities](burden.md)
