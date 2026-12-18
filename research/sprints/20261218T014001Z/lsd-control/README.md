# Which libraries can serve as a muscle LSD1 control?

**X08a–b and X09a–d · 18 December 2026 UTC · AI-assisted preliminary mouse data audit**  
[Evidence and code](methods.md) · [Independent SBMA question](../muscle/M05.md) · [Earlier timing challenge](../function/)

**For reuse of GSE230546, the evidence supports comparing MLVQ45–47 as controls with MLVQ48–50 as the muscle LSD1 mutant group in the six-column matrix.** The archive description for MLVQ48 conflicts with the biological signals and a published figure. Treat MLVQ51 and 52 as unresolved. Their descriptions also conflict with their expression profiles. Keep the submitted fields intact and confirm with the original sample key before using them.

This is an audit of a **separate** reference study, [Cai and colleagues, 2024](https://doi.org/10.1038/s41467-024-47846-9). Its untreated genetic comparison can help test hypotheses about LSD1 in mouse muscle. The [SBMA intervention study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig7) involved a different context, including a second molecular target. These mice provide no direct evidence of SBMA efficacy.

## X08a · An unexpected split

At 04:04 I proposed comparing the SBMA RNA pattern to an independent muscle knockout. By 04:09 the [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE230546) had revealed eight descriptions, but its [count matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE230nnn/GSE230546/suppl/GSE230546_S22186_read_counts.txt.gz) had six columns. I expected the last two columns to separate from the first four. The positive control failed in an informative way at 04:15.

| MLVQ | GEO sample description, abbreviated | Processed Kdm1a per million | Raw Kdm1a hits | Raw Cre marker hits |
|---:|---|---:|---:|---:|
| 45 | [Control 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226653) | 21.81 | 24 | 0 |
| 46 | [Control 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226654) | 21.86 | 31 | 0 |
| 47 | [Control 3](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226655) | 26.73 | 50 | 0 |
| **48** | [Control 4](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226656) | **3.88** | **8** | **423** |
| 49 | [Mutant 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226657) | 3.07 | 1 | 417 |
| 50 | [Mutant 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226658) | 3.47 | 5 | 442 |
| **51** | [Mutant 3](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226659) | — | **44** | **0** |
| **52** | [Mutant 4](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7226660) | — | **30** | **0** |

Kdm1a encodes LSD1. The first principal component separates the first three from the next three columns and explains 50.1% of the variation, 50.0% with Kdm1a omitted. The last two rows in the table have no matrix column. [Processed counts and PC1](results/counts.csv) · [Raw target counts](results/target.csv) · [Cre marker controls](results/driver.csv)

Raw counts are technical diagnostics in the first 1.8 million RNA reads per public library. They are on a different scale from the processed values. A zero refers to this subset and marker rule.

## X09 · Could the six columns simply have been renamed?

**X09a. Forecast 04:15, results 04:21–04:22.** A plausible alternative was an analysis of three controls and three mutants relabeled consecutively, with the fourth matrix column actually derived from raw run 49 or later. Both nonoverlapping 900,000-read blocks match all six matrix columns to their named raw runs. The target was excluded. Across 7,625 and 7,642 genes in the two blocks, the smallest advantages over the runner-up in centered Pearson correlation were 0.260 and 0.239. Individual best matches and a joint one-to-one match agreed under 36 analysis settings. The same run can have an incorrect description in more than one archive. [Comparisons](results/identity.csv) · [Sensitivity](results/panels.csv)

**X09b. Forecast 04:22, results 04:24.** The [Methods and Supplementary Fig. 1h–j](https://pmc.ncbi.nlm.nih.gov/articles/PMC11053113/) identify a muscle Cre driver in the mutant comparison. The predicted Cre marker was abundant specifically in 48–50, the low-Kdm1a group. No hits occurred in the remaining five runs under the same screen. The result held at three match lengths, with no reversed-marker hits or matches in 142,604 reference mouse transcripts. This is independent marker information in the same sequencing runs. It does not establish DNA genotype or the extent of recombination.

**X09c. Forecast 04:22, results 04:24.** Train a signed expression score on 45–47 versus 48–50, again excluding Kdm1a. On a scale from 0 at the first group center to 1 at the second, both additional runs fall near the first group, at 0.046 and 0.130. Leaving each of 45–50 out in turn also places it on the expected side of 0.5. Agreement persists across [24 settings](results/projection.csv). An alternative cohort, genetic construct, technical batch, or additional treatment could also affect these results. Do not silently add 51 and 52 to the reference group.

**X09d. Prediction 04:25 after seeing a figure, calculation 04:26.** The [published supplemental Figure R1, PDF p. 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC11053113.1/41467_2024_47846_MOESM2_ESM.pdf#page=9) gives three control columns followed by three knockout columns. I expected those columns to match MLVQ45–50 in order. With median-ratio normalization, an exhaustive comparison of all 720 orders in 41 respiratory complex I genes picks exactly that order. It also ranks first in two distinct sections covering 48 other respiratory genes and 20 lipid genes. Within-gene rank scores are 0.996, 0.999 and 0.997. Raw counts or a simple total-count normalization can perform worse and change the top order. The figure and expression data are different representations of the same experiment. [Order and normalization checks](results/alignment.csv)

**Interpretation.** The evidence favors the expected three versus three in the figure. It would be wrong to infer from a GEO label alone that the original authors analyzed a misassigned control. No evidence here establishes how every downstream analysis was performed. A minimal resolution would be a table linking the eight GSM accessions to genotype, inclusion and matrix column, with clarification of the two additional runs.

## X08b · The grouping matters for secondary analyses

**04:27 forecast after the sample checks, 04:30–04:31 results.** I expected the grouping supported by the figure to come closer to the published 2,669 differentially expressed genes. It did under all six read filters. The exact count was never recovered. Results refer to more than 50 reads and P < 0.05. Methods also specify fold change outside 0.77–1.3. I approximated the two designs in PyDESeq2 and applied coverage and fold filters to fitted results.

| Interpretation of read requirement | 3 controls, 3 mutants | 4 controls, 2 mutants |
|---|---:|---:|
| Any positive count, nominal P and fold | 2,385 | 1,171 |
| More than 50 reads in total, nominal P and fold | 2,249 | 1,141 |
| More than 50 reads in every column, nominal P and fold | 1,512 | 805 |
| More than 50 reads in total, adjusted P and fold | 1,417 | 47 |

The last row is a separate sensitivity with adjusted P < 0.05. Uncertain filtering sequence, software, gene handling and unobserved covariates limit interpretation. The 3:3 Kdm1a expression ratio is 0.137 versus 0.167 under 4:2. The nominal P values for the three lipid rows I read as starred in R1 were 0.00031 for Acads, 0.318 for Echs1 and 0.000018 for Pcx under 3:3. Only two of three pass. Echs1 also misses nominal significance under 4:2. Exact tests behind the stars remain unknown. [All count rules](results/contrasts.csv) · [Example genes](results/examples.csv)

**Impact.** X08a 3/10 for identifying a control failure, X08b 4/10 for the quantitative sensitivity, X09a 4/10, X09b 5/10, X09c 3/10 and X09d 5/10. Confidence is high that the figure and molecular signals support a three-by-three grouping of the six columns. Confidence is lower about the status of the other runs and transfer to SBMA. The immediate beneficiaries are analysts using this model to interpret muscle LSD1 action, including those evaluating SBMA interventions. Potential 6/10 for SBMA if a validated reference distinguishes genuine target response from muscle composition and stage in an independent experiment. No clinical inference.

The PubMed-linked record [PMID 38670969](https://pubmed.ncbi.nlm.nih.gov/38670969/), Europe PMC title and article searches and Crossref DOI record revealed no linked correction in the checks on 18 December 2026. Changes in archive metadata can occur independently of journal corrections.
