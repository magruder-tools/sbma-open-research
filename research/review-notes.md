# SBMA evidence review · 17 December 2026

**What changed.** We corrected three labels in our PRISM transcription and clarified how to read the CRECKET sample size. Other findings remain conditional on study definitions or analysis choices. This AI-assisted secondary review has no documented external peer review. It offers questions for investigation and cannot establish a clinical recommendation.

[Corrections](#corrections-to-our-record) · [Interpretation](#what-the-numbers-can-support) · [13 open clarifications](#clarification-needed) · [All 57 entries](#how-to-read-the-register) · [Run the checks](#reproduce-the-checks) · [JSONL](review_register.jsonl)

The [snapshot reviewed](https://github.com/magruder-tools/sbma-open-research/tree/99ffe48e6c7e85e350b9e4119adb6f4dcc6fb965) preserves the original text and calculations. We kept the historical CSVs and added separate reviewed copies. Cite the primary source for observations. For a project calculation give its ID, input, assumptions and a permalink to the exact Git commit used. The [historical release](https://github.com/magruder-tools/sbma-open-research/releases/tag/v0.4.0) predates these notes.

## Corrections to our record

### PRISM employment labels

For [CO-16](prism-table-audit/README.md), use the [reviewed input](prism-table-audit/rows-reviewed.csv) and [reviewed output](prism-table-audit/audit-reviewed.csv). Compare [the original transcription](prism-table-audit/rows.csv) with [Alqahtani et al., Table 1, p. 3](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa#page=3).

| Published count | Earlier project label | Reviewed label |
| ---: | --- | --- |
| 47 | retired | on disability |
| 4 | category 4 | neither working nor on disability |
| 83 | category 5 | retired |

The changes affect labels only. Three **other** printed pairs remain incompatible with the tested denominators and display rules in the [41-row calculation](prism-table-audit/results.txt). They concern other employment (7, 7.3%), speech as first weakness (4, 17%) and noninvasive ventilation under 16 hours per day (22, 0.5%). See [Table 1](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa#page=3) and [Table 2](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa#page=4). The check cannot identify whether a count, percentage, denominator or assumption should change. The [2024 notice](https://doi.org/10.1212/CPJ.0000000000200416) concerns disclosures and does not resolve these rows.

### CRECKET recruitment

For [TE-10](treatment-evidence/README.md#te-10--the-crecket-clinical-outcome-report-remains-a-discoverability-gap), read 45 as **planned enrollment**. On review, [UMIN000012503](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000014611) listed 45 in the target sample size field and left the actual enrollment field blank. The [protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5859194/) supplies the design. The blank field leaves the actual number enrolled and any treatment effect unresolved. A linked results report could change this assessment.

## What the numbers can support

| Entry | Defensible interpretation | What remains open |
| --- | --- | --- |
| [CO-01](#co-01) · Fatigue | [PRISM Table 3 and Methods](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa#page=6) report subgroup comparisons. The [project program](clinical-evidence/prism_fatigue_check.py) enumerates binary tables under a two-sided exact-test convention. | Total enrollment was 232. The denominator for the reported 96.5% fatigue item needs verification. Confirm the tested outcome, tails and adjustment family before drawing conclusions about subgroup differences. |
| [CO-17](#co-17) · Composite | [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581920/#Tab2) labels each visit with 54. The [continuous rounding calculation](functional-composite-audit/results.csv) gives 49 as the only common integer under its assumptions. | A simple average of 49 integer changes on the revised ALS Functional Rating Scale (ALSFRS-R) rounding to −0.74 would require an integer sum in [−36.505, −36.015]. There is none. The paired count, weighting, missing-data rules and formulas need confirmation. Five exclusions cannot be inferred. |
| [TE-04](#te-04) · AJ201 | In the [sponsor presentation, slides 14–15](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf#page=15), 73% appears to mean 11 of 15 people with stable or improved walking were assigned active treatment. The apparent within-arm fractions are 11/17 and 4/6. | If those six controls are a subset of eight and the same binary definition applies, the difference 11/17 − (4 + k)/8 for k = 0, 1 or 2 ranges from −10.3 to +14.7 percentage points. This scenario range has no confidence level. Membership, thresholds and reasons for the two unaccounted observations remain unknown. |
| [CO-10](#co-10) · Biomarker accuracy | [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), [Supplemental Fig. 2](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf), report a mean discovery area under the curve of 0.94 for individual proteins. The separate UCL cohort measured 13 of the 40 proteins, 10 with nominal P < 0.05. | A combined classifier and a direct SBMA versus ALS comparison would each need separate evaluation. Check reuse of discovery controls in the Nido comparison. |
| [ME-01](#me-01) · Mouse RNA | [Kuo et al.](https://doi.org/10.1172/jci.insight.203215) and [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) allow two distinct comparisons. Treated mutants have higher mean Eda2r RNA than wild type in these data. Against mutant vehicle, the direction changes with scaling. | Four animals per group leave substantial uncertainty. Check the [contrasts](molecular-evidence/README.md) and the [source workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) before proposing any biological mechanism. |

The [CO-17 tongue-pressure check](functional-composite-audit/README.md#secondary-finding-the-tongue-pressure-change-is-not-identified-by-the-printed-marginal-means) separates an unconfirmed supplemental reading from a calculation using Table 2 alone. The latter also requires comparable paired observations and conventional summary statistics.

**Avoid double-counting.** [PRISM](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa) informs CO-01, CO-13, CO-16 and CO-19. [PIONEER KD](https://clinicaltrials.gov/study/NCT06411912?tab=results) informs TE-11, CO-02 and CO-03. ME-01 and ME-02 use the same mouse dataset. Two coding passes on [the same items](patient-priority-coverage/theme_mapping.csv) do not add participants. Treat shared papers, controls, registries and extensions as possible overlaps until the units are reconciled.

## How to read the register

Each ID has its own source locations, a competing explanation or limitation, and a proposed check. The categories below are editorial judgments for this review. They do not rate the quality of an entire study. A clarification request does not establish a source error. The other 44 entries also have limitations.

| Category | IDs | Meaning |
| --- | ---: | --- |
| [Clarification needed](#clarification-needed) | 13 | A material definition, denominator, mapping or source detail remains unresolved. |
| [Conditional](#conditional) | 19 | The inference depends on stated assumptions or an estimator. |
| [Exploratory](#exploratory) | 12 | A hypothesis or sensitivity analysis needs further testing. |
| [Descriptive](#descriptive) | 13 | A report, extraction or comparison has a limited scope. |

Use the [original index](evidence_index.csv) and [review JSONL](review_register.jsonl) together. See the [field guide](methods/evidence_index_README.md) for the join. Multiple links can refer to the same study. Some links are restricted, mutable or lead to downloads. Inclusion documents the investigation route. It does not certify that every link is currently accessible or that every claim has been independently reproduced.

## Reproduce the checks

From a clean checkout with Git line-ending conversion disabled, run the following commands. The first uses the Python standard library. The second runs repository scripts on temporary copies and also needs SciPy. The review used Python 3.12, SciPy 1.17.0 and NumPy 2.3.5.

```sh
python research/methods/verify_review.py
python research/methods/verify_review.py --rerun
```

The [verifier](methods/verify_review.py) checks local references, all 57 ID matches, reviewed PRISM differences and [review digests](methods/review_checksums.sha256). It reruns the original PRISM script against a temporary copy of the reviewed input. It also checks the conditional arithmetic for CO-17 and TE-04. With `--rerun`, it additionally rebuilds the original index and other outputs in the [15-program list](methods/review_targets.json). Of 24 historical outputs, 15 matched byte for byte and nine differed only by CRLF versus LF in the review environment.

Of 15 entries in four historical checksum lists, five differed on the checked-out bytes. Converting line endings in memory from LF to CRLF reproduced each historical digest for [three Japanese tables](japan-certificate-demography/output_checksums.sha256) and [two PIONEER CSVs](pioneer-endpoint-audit/SHA256.txt). The [participation](participation-survey-audit/output_checksums.sha256) and [urinary](urinary-biomarker-audit/output_checksums.sha256) lists matched directly. The verifier reports byte differences separately from content changes. Reproducing a calculation checks implementation on these inputs. Source transcription, study validity and patient outcomes require separate evidence.

### Mouse expression check

For ME-01 and ME-02 only, place the public [gene counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/suppl/GSE305395_07587-ZY_gene_expected_count.csv.gz), [sample metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/soft/GSE305395_family.soft.gz) and [Supplemental Table 4](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) in one folder with their original filenames. This optional check uses openpyxl 3.1.5. It verifies file hashes before reading. A mismatch requires reviewing the new source version. No raw data are included.

```sh
python research/molecular-evidence/recheck_counts.py /path/to/downloads
```

The [program](molecular-evidence/recheck_counts.py) reports group mean ratios under two scaling methods and ranges from omitting one animal per group. Those ranges are sensitivity checks. They do not measure sampling confidence or duplicate the authors’ fitted model. Compare Eda2r with the authors’ ASO vs. vehicle sheet, row 8894.

## Clarification needed

The following questions complement the older [validation priorities](validation-priorities.md). To propose a resolution, include the ID, exact version and source location, relevant aggregate values, alternative interpretation and remaining uncertainty. See [contribution guidance](../CONTRIBUTING.md).

| ID | Evidence needed |
| --- | --- |
| [CO-16](#co-16) | PRISM counts, percentages and denominators for three rows |
| [CO-01](#co-01) | PRISM fatigue counts, outcome and exact-test settings |
| [CO-17](#co-17) | Paired counts and standard-error definitions for the functional composite |
| [TE-10](#te-10) | Actual recruitment and primary outcome in CRECKET |
| [TE-11](#te-11) | PIONEER KD adjusted estimate, interval and visit definitions |
| [TE-08](#te-08) | Dutasteride serious falls, coding and reporting windows |
| [TE-09](#te-09) | Cohort overlap and analysis populations in the Japanese pooled report |
| [TE-13](#te-13) | Exercise pilot denominators, period effects and estimator |
| [CO-11](#co-11) | Source for the specific cardiac imaging modality |
| [DE-04](#de-04) | Direct provider entry versus broader record eligibility |
| [DE-07](#de-07) | Carrier counts and index dates in the Slovak series |
| [GE-04](#ge-04) | Independent measurements near the repeat threshold |
| [ME-06](#me-06) | Donor versus clone identity in public sample labels |

### CO-16

[PRISM employment labels and three numerical questions](prism-table-audit/README.md#co-16--three-countpercentage-inconsistencies-in-prism-sbma) · Source links [1](https://doi.org/10.1212/CPJ.0000000000200213) · [2](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa) · [3](https://doi.org/10.1212/CPJ.0000000000200416)

PRISM Table 1 p. 3 and Table 2 p. 4. Disclosure notice as context.

**Interpretation**

Use the reviewed labels for Table 1 employment. The three different arithmetic flags in Tables 1 and 2 remain unresolved. No numerical substitutions.

Our original transcription mislabels three employment categories. Three separate count–percentage pairs require clarification of counts, rounding and denominators.

**Next check**

Confirm the three printed pairs and response denominators with the journal or authors. Retain the reported numbers until resolved.

### CO-01

[Fatigue comparisons in Table 3](clinical-outcomes/README.md#co-01--fatigue-subgroup-statistics-warrant-clarification) · Source links [1](https://doi.org/10.1212/CPJ.0000000000200213) · [2](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa) · [3](https://doi.org/10.1212/CPJ.0000000000200416)

PRISM Table 3, fatigue row by duration and CAG. Methods and footnotes.

**Interpretation**

The study total of 232 need not be the fatigue item denominator. The project assumes a binary comparison and a probability-ordered two-sided Fisher test.

Participant counts, binary prevalence, test tails and exact-test convention are assumed. The original code or contingency tables could identify a different target.

**Next check**

Confirm counts, denominators, comparison definitions and test settings.

### CO-17

[What does the implied denominator mean?](functional-composite-audit/README.md#co-17--functional-composite-longitudinal-summaries-imply-a-smaller-analysis-denominator) · Source links [1](https://doi.org/10.1038/s41598-022-22322-w) · [2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581920/) · [3](https://www.nature.com/articles/s41598-022-22322-w.pdf#page=5) · [4](https://www.nature.com/articles/s41598-022-22322-w.pdf#page=3) · [5](https://www.nature.com/articles/s41598-022-22322-w.pdf#page=4) · [6](https://pmc.ncbi.nlm.nih.gov/articles/instance/9581920/bin/41598_2022_22322_MOESM1_ESM.pdf)

Inagaki Table 2 p. 5, Table 1 p. 3, definitions p. 4 and Supplementary Table 1.

**Interpretation**

49 is a conditional arithmetic result. The actual paired sample sizes remain unknown. Table 2 labels the visit columns with 54.

The effective divisor can reflect the estimator. A mean of −0.74 cannot be obtained by rounding the ordinary average of 49 integer changes. Do not infer five exclusions.

**Next check**

Verify paired counts and the definitions of the standard error and standardized response mean for each endpoint. Compare baseline tongue pressure in Table 2 with Supplementary Table 1. The earlier reading of 18.4 kPa in the supplement remains unconfirmed here.

### TE-10

[CRECKET recruitment target and primary outcome](treatment-evidence/README.md#te-10--the-crecket-clinical-outcome-report-remains-a-discoverability-gap) · Source links [1](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000014611) · [2](https://neurology-jp.org/Journal/public_pdf/56_supplement_03.pdf) · [3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5859194/)

UMIN000012503, Target sample size and Result sections. Conference abstracts MSP-18-3/4 and published protocol.

**Interpretation**

The registry gives a target of 45. Actual enrollment, number analyzed and primary effect remain unconfirmed in this review.

A target sample size cannot establish actual enrollment or a treatment effect. Seek a numerical primary analysis linked to this trial ID.

**Next check**

Look for a result explicitly linked to UMIN000012503 and its primary endpoint.

### TE-11

[PIONEER KD and lean muscle volume](pioneer-endpoint-audit/README.md#te-11--how-much-precision-did-the-public-pioneer-kd-results-provide) · Source links [1](https://clinicaltrials.gov/study/NCT06411912?tab=results) · [2](https://clinicaltrials.gov/api/v2/studies/NCT06411912) · [3](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=54) · [4](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download)

NCT06411912 registry results, protocol pp. 54–55 and CTIS pp. 8 and 10.

**Interpretation**

Separate the adjusted treatment-by-time analysis from the project’s unadjusted final-visit calculation. Statistical nonsignificance does not establish equivalence.

A crude final change cannot reconstruct the prespecified slope. Keep the sponsor estimates, secondary outcomes and unadjusted project comparisons separate.

**Next check**

Recover the adjusted effect estimate, interval and analysis definition.

### TE-08

[Serious falls across two reporting systems](treatment-evidence/README.md#te-08--serious-fall-reporting-differs-between-publication-and-trial-registry) · Source links [1](https://ars.els-cdn.com/content/image/1-s2.0-S1474442210703215-mmc1.pdf) · [2](https://clinicaltrials.gov/study/NCT00303446?tab=results)

NCT00303446 adverse events versus journal supplement, serious-event narratives.

The unit may be events, participants or selected narratives. Reconcile coding and windows before calling the two records inconsistent.

**Next check**

Align dates and definitions for events, people and hospitalizations.

### TE-09

[A pooled Japanese follow-up](treatment-evidence/README.md#te-09--a-pooled-japanese-academic-follow-up-report-provides-uncertain-long-term-results) · Source links [1](https://kaken.nii.ac.jp/file/KAKENHI-PROJECT-18K07523/18K07523seika.pdf)

KAKEN 18K07523 summary, Figure 1 and Table 2.

Do not convert 392 pooled records into new patients. Clarify the gap of 15 records and model repeated observations before pooling.

**Next check**

Reconcile the analysis populations and the time origin for each slope.

### TE-13

[Which participants contributed fitness scores?](exercise-pilot-audit/README.md#te-13--published-fitness-change-summaries-and-p-values-in-the-2019-exercise-pilot-do-not-uniquely-identify-the-analysis) · Source links [1](https://doi.org/10.1007/s00415-019-09316-x) · [2](https://link.springer.com/article/10.1007/s00415-019-09316-x) · [3](https://clinicaltrials.gov/study/NCT02156141) · [4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12479135/)

Heje abstract, Figure 1 and NCT02156141 design.

Order, attrition, training carryover and regression to the mean could mimic training benefit. The unit is the participant in a crossover.

**Next check**

Obtain the endpoint-specific counts and definitions of the paired and sequence contrasts.

### CO-11

[Which cardiac imaging test was used?](clinical-outcomes/README.md#co-11--a-cardiac-guidance-citation-refers-to-a-different-imaging-modality) · Source links [1](https://doi.org/10.1111/ane.12140) · [2](https://www.research.unipd.it/retrieve/e14fb268-5d34-3de1-e053-1705fe0ac030/Acta%20Neurol%20Scand%202013%20Dec%20128%286%29%20e30-2.pdf) · [3](https://doi.org/10.1503/cmaj.250180)

Querin 2013, methods and modalities. Canadian guidance p. E991.

The cited methods cannot substantiate a cardiac MRI claim. This is a citation-scope question and does not rule out other MRI evidence.

**Next check**

Trace the imaging statement to a series that actually used the specified modality.

### DE-04

[A US chart review and the denominator problem](diagnostic-evidence/README.md#de-04--one-us-chart-study-cannot-establish-diagnostic-code-predictive-value-from-its-published-margins) · Source links [1](https://www.medrxiv.org/content/10.64898/2026.06.07.26355122v1.full#T1) · [2](https://medinform.jmir.org/2026/1/e103543/)

Preprint Table 1 and final JMIR appendix, record inclusion fields.

Direct entry and eligibility by a related field have different denominators. A ratio of counts across the two definitions is invalid.

**Next check**

Obtain the case count within the exact provider-entered subset.

### DE-07

[Affected men and carriers in a registry](diagnostic-evidence/README.md#de-07--registry-totals-can-mix-affected-men-and-female-carriers) · Source links [1](https://nmo.sk/files/7publikacia_2025-P.Spalek-H.Zelinkova-K.Lexov.pdf) · [2](https://slovak.statistics.sk/ExportPdf2/PdfExportSrvlt?Document=0b6312c8-bb82-4d54-aaa3-891c5b6deb1b)

Slovak report, narrative and tables on male cases and female carriers. Population source for denominator.

Conflicting carrier counts and differing index dates require reconciliation before constructing a point prevalence estimate.

**Next check**

Reconcile status, residency and date before quoting a population rate.

### GE-04

[How well is exactly 38 represented?](genetic-evidence/README.md#ge-04--validation-at-exactly-38-repeats-merits-confirmation) · Source links [1](https://doi.org/10.1093/brain/awad050) · [2](https://doi.org/10.1038/s41591-024-03190-5)

Zanovello Tables S1/S3 and Ibañez Tables S3/S7/S9.

Selected benchmarks may omit other validation sets. A shortage of exact-boundary specimens does not estimate the error probability at 38.

**Next check**

Identify independent reference measurements for calls at the boundary.

### ME-06

[Count donors before cell lines](molecular-evidence/README.md#me-06--human-cell-line-count-differs-from-independent-donor-count-in-one-dataset) · Source links [1](https://doi.org/10.1186/s13041-020-0561-1) · [2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142612)

Onodera Table 1, donor and clone IDs compared with GEO labels.

Within-donor clones are correlated. Reconcile the unsettled label before treating group size or donor independence as certain.

**Next check**

Retain donor groups and flag the unmatched identifier.

## Conditional

### GE-02

[A sensitivity check at 36 and 38 repeats](genetic-evidence/README.md#ge-02--a-two-repeat-threshold-change-cannot-explain-the-whole-marginal-gap) · Source links [1](https://doi.org/10.1038/s41586-026-10345-6) · [2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM3_ESM.zip) · [3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM4_ESM.pdf)

Pounraja supplementary Tables 4, 11 and 12, European rows for 36 and 38 repeats. Published review pp. 18–19.

**Interpretation**

The lower bound pertains to the stated threshold exercise with one side fixed. It does not quantify full harmonization.

The conservative sum may double-count calls and handles just one reclassification. It cannot exclude every possible alignment or calibration difference.

**Next check**

Compare the same people with the same threshold and workflow definitions.

### GE-03

[Agreement near 38 repeats](genetic-evidence/README.md#ge-03--a-high-overall-correlation-can-obscure-disagreement-at-the-disease-associated-cutoff) · Source links [1](https://doi.org/10.1210/clinem/dgae302) · [2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11570371.1/dgae302f2.jpg)

Sasako Figure 2B and Table 1.

Points can overlap and a single mark may represent many observations. High whole-range correlation can coexist with clinically relevant threshold discordance.

**Next check**

Recover the paired classification table near the threshold.

### TE-04

[What the highlighted 73% describes](treatment-evidence/README.md#te-04--aj201-presentation-uses-responder-share-percentages) · Source links [1](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf)

AnnJi April 8, 2026 presentation, slides 14–15, walking bars.

**Interpretation**

73% is the treated share of apparent responders on the walking chart. Within-arm proportions read from the chart are 11/17 and 4/6. The reason for the different placebo totals is unknown.

The proportion of responders assigned active depends on allocation. Unknown composition of the plotted subset and ambiguous thresholds prevent an efficacy comparison.

**Next check**

Recover the full denominator and outcome for each arm at that visit.

### TE-05

[Did the same people improve across measures?](treatment-evidence/README.md#te-05--aj201-margins-do-not-show-whether-the-same-individuals-improved) · Source links [1](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf)

AnnJi slide 15, three sets of stacked bars.

**Interpretation**

The chart gives marginal counts. The same people need not meet the criteria on different measures.

Margins allow mutually incompatible patient histories. No single count of simultaneous responders follows even if all outcomes use the same people.

**Next check**

Use a joint outcome table with missing visits identified.

### TE-07

[Falls in a dutasteride trial](treatment-evidence/README.md#te-07--the-dutasteride-fall-signal-is-sensitive-to-the-statistical-test) · Source links [1](https://doi.org/10.1016/S1474-4422(10)70321-5)

Fernández-Rhodes adverse-event table, participants reporting a fall.

One nominal result shifts across conventional tests. A secondary safety count, multiple testing and the wide risk interval do not support a fall-prevention claim.

**Next check**

Report the effect and interval alongside the prespecified test.

### TE-12

[BVS857 and excluded scans](bvs857-missingness-audit/README.md#te-12--the-bvs857-mri-point-contrast-can-be-sensitivity-checked-without-inventing-individual-outcomes) · Source links [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6415539/) · [2](https://www.clinicaltrialsregister.eu/ctr-search/trial/2013-002608-15/results) · [3](https://www.novctrd.com/ctrdweb/patientsummary/patientsummaries?patientSummaryId=168#page=7)

Grunseich Table 3 and Methods. EudraCT 2013-002608-15 results. Sponsor summary p. 7.

An arithmetic tipping point can require an implausible value. It still leaves the missingness mechanism and clinical meaning unresolved.

**Next check**

Compare the sensitivity calculation with the trial’s adjusted estimate.

### CO-02

[MRI and walking on a standardized scale](clinical-outcomes/README.md#co-02--placebo-cohort-mri-changes-were-larger-on-a-descriptive-standardized-scale) · Source links [1](https://clinicaltrials.gov/study/NCT06411912?tab=results) · [2](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=55) · [3](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download)

Registry results for placebo thigh volume and walking. Protocol §9.5, CTIS summary.

A standardized mean change depends on variability, eligibility and measurement noise. It cannot validate a surrogate clinical endpoint.

**Next check**

Compare the two changes within participants and relate both to daily function.

### CO-03

[The overlap at the final visit](clinical-outcomes/README.md#co-03--published-endpoint-margins-imply-substantial-mriwalking-overlap-in-pioneer-kd) · Source links [1](https://clinicaltrials.gov/study/NCT06411912?tab=results) · [2](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=55) · [3](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download)

NCT06411912 last-visit thigh MRI and day-360 walk counts. Protocol §9.5.

A set intersection does not imply contemporaneous visits, assay availability or consent to combine samples.

**Next check**

Confirm the shared visit window before calculating change correlations.

### CO-05

[A one-point change and subtle worsening](clinical-outcomes/README.md#co-05--a-one-point-modified-scale-decline-barely-distinguished-subtle-deterioration) · Source links [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13427789/)

Zanovello Figure 1 and Table 2.

Repeated intervals from 44 people violate independent-binomial assumptions. Similar rates do not prove lack of responsiveness or equivalence.

**Next check**

Repeat the comparison with one interval per person and a prespecified anchor.

### CO-06

[What a timed mobility test adds](clinical-outcomes/README.md#co-06--added-value-of-an-eight-second-timed-up-and-go-cutoff-is-unresolved) · Source links [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12195735/)

NIH falls report, Table 1 and Figure 1.

Threshold choice in the same cohort favors apparent performance. Unknown overlap with gait aids leaves the incremental yield unidentified.

**Next check**

Obtain the joint table and examine performance outside the original sample.

### CO-07

[Monthly falls and nonresponse](clinical-outcomes/README.md#co-07--frequent-falls-remain-common-even-under-a-conservative-clinic-response-assumption) · Source links [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13548335/)

UK clinic survey, response flow and monthly-fall question.

Extreme nonresponse assignments bound this invitation frame only. They cannot adjust referral or recall bias.

**Next check**

Measure falls prospectively and report the response denominator.

### CO-14

[Sleep apnea in two small series](sleep-outcomes/README.md#co-14--osa-reproducible-signal-imprecise-magnitude) · Source links [1](https://doi.org/10.1007/s00415-014-7293-z) · [2](https://doi.org/10.1007/s11325-020-02253-4)

Romigi and Langenbruch polysomnography series. Check apnea criteria and comparators.

Referral, threshold differences and the use of insomnia controls limit prevalence and risk comparisons. The two small denominators should remain separate.

**Next check**

Compare recruitment criteria and sleep measurement methods across cohorts.

### CO-15

[Missing overnight carbon dioxide readings](sleep-outcomes/README.md#co-15--nocturnal-hypercapnia-denominator-and-overlap-matter) · Source links [1](https://doi.org/10.1007/s11325-020-02253-4)

Langenbruch, overnight carbon dioxide availability and case definition.

Nonrandom missingness can change the estimate markedly. No joint apnea and hypercapnia count follows.

**Next check**

Recover measurement availability and the joint counts for both conditions.

### CO-18

[Follow-up losses in a 73-person series](natural-history-missingness/README.md#co-18--functional-score-decline-at-12-and-24-months-is-directionally-robust-to-known-endpoint-missingness-in-one-natural-history-cohort-the-36-month-contrast-is-less-identified) · Source links [1](https://doi.org/10.1038/s41598-023-44419-6) · [2](https://www.nature.com/articles/s41598-023-44419-6.pdf#page=3) · [3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/)

Blasi Table 1 and longitudinal analysis, original SBMAFRS range.

A worst-case mean bound does not identify a within-person slope. Participants who remain may differ systematically from those lost.

**Next check**

Report observed, paired and full-cohort estimates separately.

### DE-03

[An age ceiling excludes older participants](diagnostic-evidence/README.md#de-03--age-restrictions-can-exclude-many-older-sbma-patients-before-code-validation) · Source links [1](https://www.nanbyou.or.jp/entry/5354) · [2](https://www.nanbyou.or.jp/wp-content/uploads/2026/11/2025koufu_age.pdf) · [3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12486410/)

FY2025 age table, designated disease 1 and payer database inclusion criteria.

The upper bound assumes maximal enrollment below age 75. Certificate holders are a selected subset of the affected population.

**Next check**

Report the age exclusions before estimating case capture.

### DE-08

[Two liver scans with equal positive counts](clinical-ascertainment/README.md#de-08--paired-imaging-results-hide-individual-level-disagreement) · Source links [1](https://doi.org/10.1212/WNL.0000000000004748) · [2](https://pmc.ncbi.nlm.nih.gov/articles/PMC6390113/) · [3](https://old.actamyologica.it/wp-content/uploads/2019/01/Riv_Acta_myol_3_2018.pdf#page=17)

Guber paired imaging counts, compared with Francini-Pesenti and the Acta Myologica full issue.

The intersection follows only for the same participants and definitions. Agreement does not establish either test as the reference standard.

**Next check**

Preserve both the intersection and the union when comparing cohorts.

### DE-09

[Cholesterol definitions change the count](clinical-ascertainment/README.md#de-09--an-exact-dual-lipid-union-exposes-phenotype-definition-mismatch) · Source links [1](https://doi.org/10.1136/jnnp-2015-311305) · [2](https://www.ean.org/fileadmin/user_upload/ean/congress-2023/EAN2023AbstractBook.pdf#page=587) · [3](https://pubmed.ncbi.nlm.nih.gov/37389590/)

Querin cohort and thresholds. Park EAN EPO-404 and journal abstract as context.

A broad composite can inflate the positive count. Treatment and threshold differences limit comparison, and conference and journal estimates may overlap.

**Next check**

Compare identical thresholds and account for medication use and other lipid measures.

### DE-10

[Certificate counts over a decade](japan-certificate-demography/README.md#de-10--broad-population-demographic-change-does-not-explain-the-increase-in-japanese-sbma-certificate-holdings) · Source links [1](https://www.nanbyou.or.jp/entry/5354) · [2](https://www.nanbyou.or.jp/wp-content/uploads/2025/07/2015koufu_age.pdf) · [3](https://www.nanbyou.or.jp/wp-content/uploads/2025/07/2018koufu_age.pdf) · [4](https://www.nanbyou.or.jp/wp-content/uploads/2026/11/2025koufu_age.pdf) · [5](https://www.stat.go.jp/data/jinsui/pdf/201612.pdf#page=7) · [6](https://www.stat.go.jp/data/jinsui/pdf/201909.pdf#page=1) · [7](https://www.stat.go.jp/data/jinsui/pdf/202510-202605.pdf#page=7) · [8](https://www.mhlw.go.jp/content/10905000/001572526.pdf) · [9](https://www.nanbyou.or.jp/entry/234)

Annual certificate tables FY2015–2025, disease 1. Compare population tables and eligibility changes.

Stable shares above age 60 can obscure within-band changes. Uptake, access, survival and eligibility confound any incidence interpretation.

**Next check**

Compare certification practices, access and retention across years.

### DE-11

[What the participation survey can support](participation-survey-audit/README.md#de-11--respondent-comparisons-and-participation-planning-need-item-specific-and-invitation-frame-denominators) · Source links [1](https://doi.org/10.1212/NXG.0000000000200336) · [2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807491/)

Yamada, invitation flow, classifications and item counts.

Invitation records may not be unique people. Nonresponse and incomplete classification leave population contrasts unidentified.

**Next check**

Retain the invitation, respondent and item denominators for each comparison.

## Exploratory

### TE-02

[Early versus later disease](treatment-evidence/README.md#te-02--the-original-early-versus-late-interaction-remains-uncertain) · Source links [1](https://doi.org/10.1016/S1474-4422(10)70182-4) · [2](https://www.jstage.jst.go.jp/article/clinicalneurol/52/11/52_1207/_pdf) · [3](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf)

06DB first-swallow duration subgroups. Compare the Japanese review and A100.

Unadjusted reconstructed variances can differ from the trial model. A favorable result within one stratum does not itself establish an interaction.

**Next check**

Obtain the direct treatment-by-duration interaction and its interval.

### TE-06

[Did starting function modify the exercise effect?](treatment-evidence/README.md#te-06--exercise-subgroup-differences-merit-a-direct-interaction-estimate) · Source links [1](https://doi.org/10.1002/acn3.208)

Shrader Figure 2 and subgroup supplement.

Plot readings, cut points and multiple subgroup choices could produce a favorable contrast. Keep the primary total-score result visible.

**Next check**

Check the direct interaction with baseline ability using the trial’s analysis model.

### CO-04

[When walking distance and a rating disagree](clinical-outcomes/README.md#co-04--walking-distance-and-walking-scale-scores-can-disagree) · Source links [1](https://doi.org/10.1371/journal.pdig.0001416) · [2](https://doi.org/10.1371/journal.pdig.0001416.s001) · [3](https://doi.org/10.1007/s00415-026-14032-4) · [4](https://doi.org/10.2340/16501977-2222)

Doreswamy S1 Data, walking distances and item scores. Compare threshold sources separately.

Distance thresholds depend on population, measurement variability and follow-up selection. Check stance values independently of distance.

**Next check**

Compare paired walking measures in a larger cohort with an explicit missing-data analysis.

### CO-09

[Respiratory pressures over time](clinical-outcomes/README.md#co-09--respiratory-pressure-curves-may-show-change-earlier-than-seated-fvc) · Source links [1](https://doi.org/10.3390/brainsci14111057)

Annual group trajectory figure, third visit versus baseline.

Graph resolution, changing case mix and group averages prevent an inference about order of decline within a patient.

**Next check**

Check individual trajectories and timing before ranking respiratory outcomes.

### CO-19

[Two mappings of patient priorities](patient-priority-coverage/README.md#co-19--important-patient-reported-themes-are-not-all-directly-covered-by-the-functional-rating-scale) · Source links [1](https://doi.org/10.1212/CPJ.0000000000200213) · [2](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa) · [3](https://pubmed.ncbi.nlm.nih.gov/25913211/) · [4](https://www.registronmd.it/wp-content/uploads/2016/11/SBMA-FRS.pdf) · [5](https://www.urmc.rochester.edu/chet/our-expertise/outcomes/spinal-bulbar-muscular-atrophy-health-index) · [6](https://doi.org/10.1080/21678421.2026.2620454)

PRISM Table 3 and Figure 1. Hashizume scale and item form. Compare the 14 mapping rows.

**Interpretation**

Separate coding passes on the same source material provide no additional participant samples.

Two AI reviews share the same source text and may share interpretation bias. Agreement calls for adjudication by patients and raters.

**Next check**

Check the mappings with patients and raters and test responsiveness separately.

### DE-05

[Family history and time to diagnosis](diagnostic-evidence/README.md#de-05--recorded-family-history-coincided-with-a-longer-diagnostic-interval-in-one-selected-cohort) · Source links [1](https://doi.org/10.1371/journal.pone.0122279) · [2](https://doi.org/10.1371/journal.pone.0122279.s001)

Ni cohort, family history and diagnosis intervals in S1 Data.

Family history may first be learned after diagnosis. The direction cannot establish a causal delay due to prior family knowledge.

**Next check**

Separate awareness at onset from history recorded at enrollment.

### DE-06

[Repeat length and onset prediction](diagnostic-evidence/README.md#de-06--cag-repeat-length-alone-does-not-forecast-an-individuals-weakness-onset-reliably) · Source links [1](https://pmc.ncbi.nlm.nih.gov/articles/PMC4374859/) · [2](https://www.agu.ac.jp/pdf/graduate/thesis/psychology/4-1.pdf) · [3](https://doi.org/10.1210/jcem.87.8.8780) · [4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12789218/) · [5](https://doi.org/10.1093/brain/awp258)

Ni Table 1 and S1, Tanaka individual tables and comparison studies.

**Interpretation**

Observed errors apply to this fixed model in selected cohorts with recalled onset. Other model specifications remain untested here.

The external series may differ in ascertainment, age and definition of onset. Errors for this fixed model do not characterize all prediction models.

**Next check**

Evaluate calibration separately by cohort and onset definition.

### ME-01

[Residual Eda2r in mouse muscle](molecular-evidence/README.md#me-01--eda2r-rna-remains-elevated-after-ar-lowering-in-one-late-stage-mouse-cohort) · Source links [1](https://doi.org/10.1172/jci.insight.203215) · [2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) · [3](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) · [4](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/suppl/GSE305395_07587-ZY_gene_expected_count.csv.gz) · [5](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/soft/GSE305395_family.soft.gz)

Kuo, 52-week tibialis anterior, 07587-ZY counts and SOFT metadata. Supplemental Table 4, ASO versus vehicle row 8894.

**Interpretation**

Treated mutant versus wild type differs from treated versus vehicle in mutants. The latter Eda2r contrast changes direction with normalization.

Wild-type and mutant vehicle controls answer different questions. Four animals per arm, composition and scaling prevent inference of a drug-induced rise, pathway activity or equivalence.

**Next check**

Keep both comparison groups visible when interpreting the treatment response.

### ME-02

[Comparing atrophy markers across normalizations](molecular-evidence/README.md#me-02--classic-atrophy-associated-expression-markers-are-inconclusive) · Source links [1](https://doi.org/10.1172/jci.insight.203215) · [2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) · [3](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) · [4](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/suppl/GSE305395_07587-ZY_gene_expected_count.csv.gz) · [5](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/soft/GSE305395_family.soft.gz)

Kuo, GSE305395 52-week counts and Supplemental Table 4, Ar, Nfkb2, Map3k14, Trim63, Relb and Fbxo32 rows.

**Interpretation**

The same mouse cohort underlies ME-01 and ME-02. RNA abundance cannot establish protein activity or human benefit.

Transcripts can respond differently to composition or transcriptional control. Even a consistent RNA shift would not demonstrate downstream protein activation.

**Next check**

Compare evidence at RNA, protein and functional levels separately.

### ME-03

[Could muscle disuse produce a similar pattern?](molecular-evidence/README.md#me-03--a-residual-expression-pattern-is-compatible-with-a-broader-muscle-response) · Source links [1](https://doi.org/10.1038/s41597-019-0185-4) · [2](https://doi.org/10.1038/s41536-024-00353-3) · [3](https://doi.org/10.1172/jci.insight.203215) · [4](https://doi.org/10.1152/ajpcell.00352.2023)

Kuo and the linked denervation, unloading and muscle studies. Compare like tissue, age and stage.

Disuse, muscle composition or injury may generate the same pattern. Cross-model agreement cannot establish SBMA specificity.

**Next check**

Compare the pattern against relevant muscle-disuse studies before assigning a mechanism.

### ME-07

[NMRK2 and SLN across donor lines and tissues](molecular-evidence/README.md#me-07--earlier-broad-nmrk2-and-sln-hypotheses-have-been-weakened) · Source links [1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297069) · [2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) · [3](https://doi.org/10.1172/jci.insight.203215)

GSE297069 line and culture metadata, compared to GSE305395 and Kuo.

Culture time, line and donor are partly confounded. Twenty-four libraries cannot resolve inter-individual reproducibility.

**Next check**

Look for consistency across independent donors and comparable tissues.

### ME-09

[Group and individual urinary biomarker changes](urinary-biomarker-audit/README.md#me-09--a-urinary-oxidative-stress-markers-group-trend-does-not-establish-individual-progression-tracking) · Source links [1](https://doi.org/10.1002/mus.23413) · [2](https://pubmed.ncbi.nlm.nih.gov/22941760/) · [3](https://mhlw-grants.niph.go.jp/system/files/2012/123151/201231113A/201231113A0006.pdf#page=2) · [4](https://mhlw-grants.niph.go.jp/system/files/2012/123151/201231113A/201231113A0006.pdf#page=5) · [5](https://mhlw-grants.niph.go.jp/system/files/2012/123151/201231113A/201231113A0006.pdf#page=6)

Mano, Tables 3 and 5. Japanese hosted copy pp. 2, 5–6.

A shifting creatinine denominator, complete-case selection and multiple correlation tests weaken claims about oxidative injury or individual progression.

**Next check**

Assess the numerator and denominator separately and distinguish prediction from tracking.

## Descriptive

### GE-01

[Reported exome and genome frequencies differ](genetic-evidence/README.md#ge-01--population-sequencing-methods-report-substantially-different-expansion-frequencies) · Source links [1](https://doi.org/10.1038/s41586-026-10345-6) · [2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM3_ESM.zip) · [3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM4_ESM.pdf)

Pounraja supplementary Tables 4, 11 and 12, published review pp. 18–19.

**Interpretation**

The eligible totals differ. Individual overlap, truth status and comparative accuracy cannot be recovered from the margins.

Unpaired eligibility, sex and ploidy, assay definitions and reference lengths could produce the difference. Frequencies of calls cannot establish disease prevalence or comparative accuracy.

**Next check**

Reconcile sex, copy counting and inclusion rules before comparing accuracy.

### GE-05

[Genetic frequency and symptomatic prevalence](genetic-evidence/README.md#ge-05--expansion-frequency-and-clinical-disease-prevalence-need-separate-denominators) · Source links [1](https://doi.org/10.1038/s41591-024-03190-5) · [2](https://doi.org/10.1093/brain/awad050)

Ibañez Table S7, rows 27–29. Zanovello Table 1 and prevalence model.

Genetic calls and modeled prevalence depend on ascertainment, age and penetrance. Potential overlap prevents adding the denominators.

**Next check**

Report the sampled genetic fraction and modeled clinical prevalence separately.

### TE-01

[Early disease across two trials](treatment-evidence/README.md#te-01--the-early-disease-leuprorelin-swallowing-signal-differs-across-studies) · Source links [1](https://doi.org/10.1016/S1474-4422(10)70182-4) · [2](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf) · [3](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=30)

06DB duration subgroup. PMDA K106 printed p. 66, PDF p. 30, untreated early subgroup.

A difference in subgroup results across trials could reflect different onset measures or endpoints. Use a direct interaction contrast within each study.

**Next check**

Align onset, prior exposure and scoring definitions across trials.

### TE-03

[Overlap between long-term follow-up and earlier cohorts](treatment-evidence/README.md#te-03--long-term-leuprorelin-follow-up-reuses-trial-participants) · Source links [1](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf) · [2](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf)

PMDA A100 printed p. 17, notes 12–13. K101 pp. 71–74.

Extension enrollment and follow-up can select healthier or more adherent patients. The survivors are part of an earlier cohort.

**Next check**

Map which participants contribute to each analysis before pooling studies.

### CO-08

[Swallowing speed and endoscopic findings](clinical-outcomes/README.md#co-08--swallowing-speed-and-volume-can-look-preserved-despite-observed-dysfunction) · Source links [1](https://doi.org/10.1002/hbm.20603)

Dziewas, swallowing table and individual endoscopic observations.

Symptomatic selection and an external speed criterion preclude population estimates of sensitivity, specificity or aspiration risk.

**Next check**

Compare swallowing measures taken at the same visit against the same functional outcome.

### CO-10

[Which proteins reached a separate validation set?](clinical-outcomes/README.md#co-10--reported-biomarker-validation-denominators-matter) · Source links [1](https://insight.jci.org/articles/view/176383) · [2](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf)

Tebbenkamp Table 1, Figure 3 and Supplemental Figures 1C and 2. Distinguish discovery, UCL validation and Nido.

**Interpretation**

The mean discovery AUC of 0.94 summarizes individual proteins. It does not establish out-of-sample performance of a combined panel.

The discovery mean of individual ROC areas cannot validate a single combined classifier. Reused controls and unmeasured proteins limit external validation.

**Next check**

Report coverage and independent case and control counts for every validation set.

### CO-12

[Any ECG finding versus a Brugada pattern](clinical-outcomes/README.md#co-12--any-ecg-abnormality-prevalence-is-distinct-from-brugada-pattern-prevalence) · Source links [1](https://doi.org/10.1212/WNL.0000000000000434) · [2](https://nagoya.repo.nii.ac.jp/record/18884/file_preview/k10703_thesis.pdf)

Araki, ECG abnormalities and Brugada-pattern subgroup in 144 patients.

A pattern is distinct from a syndrome diagnosis. Neither count supplies an individual risk estimate.

**Next check**

Keep the exact ECG category and denominator with every estimate.

### CO-13

[Symptoms outside the functional scale](clinical-outcomes/README.md#co-13--fatigue-and-other-patient-priorities-have-limited-dedicated-coverage-on-a-functional-scale) · Source links [1](https://doi.org/10.1212/CPJ.0000000000200213) · [2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/) · [3](https://www.urmc.rochester.edu/chet/our-expertise/outcomes/spinal-bulbar-muscular-atrophy-health-index)

PRISM themes, Hashizume Table 1 and the SBMA Health Index domains.

Item wording may omit a symptom while its functional consequences affect several scores. Content coverage and responsiveness differ.

**Next check**

Pair the functional measure with direct patient reports on the missing domains.

### DE-01

[Japan’s specific billing label](diagnostic-evidence/README.md#de-01--japanese-billing-terminology-contains-an-sbma-specific-native-code) · Source links [1](https://www.hpdx.or.jp/seikyushiharai/tensuhyo/kihonmasta/kihonmasta_07.html)

June 2026 Japanese receipt master, field G121, code 8832469.

An unambiguous label can be miscoded or omitted in encounters. Verify version, sensitivity and positive predictive value against clinical records.

**Next check**

Check coding against clinical confirmation within the intended database.

### DE-02

[Identical codes across countries](diagnostic-evidence/README.md#de-02--cross-jurisdiction-icd-mappings-cannot-be-treated-as-equivalent) · Source links [1](https://sciences.orphadata.com/orphanet-scientific-knowledge-files/) · [2](https://www.orphacode.org/pack-nomenclature/) · [3](https://doi.org/10.1007/s00415-023-11842-8) · [4](https://ftp.cdc.gov/pub/health_statistics/nchs/Publications/ICD10CM/2027/)

Orphanet crosswalks, historical Korean classification and US FY2027 ICD-10-CM files.

Identical text in different code systems need not describe the same population. Preserve jurisdiction, year and mapping relation.

**Next check**

Save the country, version, native term and mapping direction with each cohort.

### ME-04

[Nerve junctions and muscle function](molecular-evidence/README.md#me-04--structural-nerve-junction-recovery-and-residual-rna-are-reported-in-related-studies) · Source links [1](https://www.jci.org/articles/view/182955) · [2](https://doi.org/10.1172/jci.insight.203215)

Lee Figures 3–4, compared with Kuo muscle samples.

Treating every junction as an independent animal would overstate precision. An anatomical difference need not be a behavioral rescue.

**Next check**

Check whether the same animals contributed both measurements.

### ME-05

[Prior work on EDA2R and SBMA](molecular-evidence/README.md#me-05--earlier-work-narrows-the-claim-of-novelty) · Source links [1](https://doi.org/10.64898/2026.09.29.755413) · [2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5076565/) · [3](https://ars.els-cdn.com/content/image/1-s2.0-S2211124716311809-mmc2.xlsx)

Grafton preprint, Giorgetti Figure 6 and Supplement S1 row 62.

Prior art limits a novelty claim even before peer review. Different ages, disease models and tissues could explain discordant responses.

**Next check**

Compare studies by model, time point and endpoint before claiming novelty.

### ME-08

[Batch differences in an early dataset](molecular-evidence/README.md#me-08--an-early-expression-dataset-has-limited-independent-biological-and-batch-information) · Source links [1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE220080)

GSE220080 sample metadata, array and probe identifiers.

If batch follows group, no model can reliably separate those effects without extra information. Check the design matrix and sensitivity to probe filtering.

**Next check**

Keep these results descriptive unless independent data resolve the batch imbalance.
