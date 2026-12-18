# Patient ascertainment, diagnostic delay and population records

SBMA Open Research · v0.1.0 · 30 November 2026

These are preliminary secondary analyses and research questions. Evidence labels are defined in the [index](../README.md). Sources are public, and no participant-level clinical files are redistributed.

## DE-01 — Japanese billing terminology contains an SBMA-specific native code
**Status: source-dictionary audit.**

The June 2026 Japanese receipt disease master contains 27,684 entries. Eight distinct seven-digit labels map to the primary ICD field G121; only the original native code 8832469 explicitly denotes SBMA, paired with MEDIS identifier 20084039 and DCPR. The other labels include SMA types II–IV. This identifies a candidate for local ascertainment; clinical positive predictive value and sensitivity remain unknown. Validate against independently confirmed affected cases and clinical records, preserving suspected-diagnosis fields.

Source: [Japanese official receipt master release](https://www.hpdx.or.jp/seikyushiharai/tensuhyo/kihonmasta/kihonmasta_07.html).

## DE-02 — Cross-jurisdiction ICD mappings cannot be treated as equivalent
**Status: source-dictionary comparison.**

The June 2026 English Orphanet release maps ORPHA:481 to broader G12.2 and 8B61.4 labels; eight Orphanet entries share both labels, including SBMA. The July 2026 joint mapping links SNOMED CT 230253001 to ORPHA:481. A Korean claims study used historical KCD-7 G12.25, while US ICD-10-CM FY2027 assigns that printed code to progressive spinal muscle atrophy. The US ICD-10-CM index files surveyed lacked an explicit SBMA-specific entry under tested names. These are classification mappings, not patient-level evidence.

Sources: [Orphadata files](https://sciences.orphadata.com/orphanet-scientific-knowledge-files/), [joint mapping release](https://www.orphacode.org/pack-nomenclature/), [Korean study](https://doi.org/10.1007/s00415-023-11842-8), [US FY2027 files](https://ftp.cdc.gov/pub/health_statistics/nchs/Publications/ICD10CM/2027/).

## DE-03 — Age restrictions can exclude many older SBMA patients before code validation
**Status: deterministic eligibility ceiling.**

Of 1,783 Japanese holders of an SBMA medical-expense certificate at end-FY2025, 305 were ≥75. A database designed to cover people younger than 75 could include at most 1,478 of these holders (82.9%) under its age rule alone. FY2015 corresponding bound: 1,066/1,230 (86.7%). These are ceilings for administrative certificate holders subject to one eligibility condition; actual enrolment, capture, prevalence, and incidence cannot be inferred.

Sources: [official age-distribution tables](https://www.nanbyou.or.jp/entry/5354), [FY2025 table](https://www.nanbyou.or.jp/wp-content/uploads/2026/11/2025koufu_age.pdf), [payer database design](https://pmc.ncbi.nlm.nih.gov/articles/PMC12486410/).

## DE-04 — One US chart study cannot establish diagnostic-code predictive value from its published margins
**Status: source comparison, unresolved.**

A single-center preprint and later peer-reviewed article describe the same 60 selected adult charts and five identified SBMA cases. The preprint describes four cases under G12.1 and one under G12.9 in the inclusion field. The final supplement lists 13 charts in which a provider directly entered G12.1 without giving the SBMA count for that particular subset. Taking 4/13 would combine incompatible definitions. Confirm source/mapped and directly entered codes, case criteria and denominator membership before calculating predictive value.

Sources: [preprint Table 1](https://www.medrxiv.org/content/10.64898/2026.06.07.26355122v1.full#T1), [journal article and appendix](https://medinform.jmir.org/2026/1/e103543/).

## DE-05 — Recorded family history coincided with a longer diagnostic interval in one selected cohort
**Status: exploratory aggregate reanalysis; two implementations agreed.**

In the public Ni et al. dataset of 155 men, recorded family history was positive for 35, negative for 110 and unknown for ten. Median onset-to-genetic-diagnosis interval was 8 years in the positive-history group and 4.5 years in the negative-history group. Fourteen of 35 and 25 of 110 waited at least ten years. The positive-history group recalled earlier first weakness on average, and also reached genetic diagnosis younger on average. When family awareness first arose is unknown. Recall and referral selection could explain the pattern, and there is no established causal effect of family awareness on delay.

Source: [Ni et al.](https://doi.org/10.1371/journal.pone.0122279), [public Supplement S1](https://doi.org/10.1371/journal.pone.0122279.s001).

## DE-06 — CAG repeat length alone does not forecast an individual's weakness onset reliably
**Status: exploratory model calibration across selected cohorts.**

A model fitted to the Ni et al. cohort was evaluated without refitting in other published cohorts. Internal leave-one-out mean absolute error was 6.49 years versus 8.39 using the training mean alone; 28/155 estimates were more than ten years off. In 33 selected Japanese participants the fixed model's error averaged 9.41 years and exceeded ten years in 16. Other cohort averages differed in direction. The outcome was recalled weakness onset in selected symptomatic cohorts; these results do not support individual forecasting or penetrance estimation.

Sources: [Ni et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4374859/), Table 1 and S1; [Tanaka et al.](https://www.agu.ac.jp/pdf/graduate/thesis/psychology/4-1.pdf), individual tables; [Dejager et al.](https://doi.org/10.1210/jcem.87.8.8780); [Roos et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12789218/); [Rhodes et al.](https://doi.org/10.1093/brain/awp258).

## DE-07 — Registry totals can mix affected men and female carriers
**Status: denominator reconciliation with unresolved source discrepancy.**

The 2024 Slovak report covering December 2023 describes 72 male patients, with 29 female carriers in the English abstract and 31 in the article body. Using 5,424,687 residents, the former total gives 18.6 per million; the latter gives 19.0 per million. The 72 male patients alone give 13.27 per million total residents. These arithmetic ratios are not confirmed point prevalence of living affected residents. Population date, status and carrier denominator require clarification.

Sources: [Slovak report](https://nmo.sk/files/7publikacia_2025-P.Spalek-H.Zelinkova-K.Lexov.pdf), [national population source](https://slovak.statistics.sk/ExportPdf2/PdfExportSrvlt?Document=0b6312c8-bb82-4d54-aaa3-891c5b6deb1b).

## Interpretation notes · 17 December 2026

- **DE-04.** Check which records have direct provider entries before using a broader inclusion count to evaluate coding accuracy. [Case definition](../review-notes.md#de-04)
- **DE-06.** Interpret the headline narrowly. The selected-cohort errors describe one fixed model of recalled weakness onset. They cannot rule out better prediction with other data or models. [Calibration check](../review-notes.md#de-06)
- **DE-07.** Keep carrier status, clinical status, residence and index date separate. A ratio from the reported totals alone cannot establish point prevalence. [Registry question](../review-notes.md#de-07)
