# Clinical outcome measurements and patient relevance

SBMA Open Research · v0.1.0 · 30 November 2026

These are preliminary secondary analyses and research questions. Evidence labels are defined in the [index](../README.md). Sources are public; no individual-level clinical data are redistributed. Numerical source checks and computational agreement do not establish independent clinical or biological replication.

## CO-01 — Fatigue subgroup statistics warrant clarification
**Status: independently recomputed arithmetic, conditional on published assumptions.**

PRISM-SBMA surveyed 232 people; 96.5% reported fatigue. Its Table 3 shows 94.7% versus 98.4% by disease duration (p=.02) and 97.8% versus 90.6% by CAG repeat group (p=.01). Under the printed subgroup-size ceilings, ordinary rounding, unweighted person-level proportions and the stated two-sided Fisher test, enumeration gives minimum p-values .13509 and .10559, respectively. The ranges are .13509–.55664 and .10559–.30161, across 84 and seven compatible integer tables. Allowing rounding or truncation leaves minima .12912 and .10134. Different outcome definitions, denominators or analyses could resolve the discrepancy. The overall fatigue prevalence remains outside this check.

Source: [Alqahtani et al.](https://doi.org/10.1212/CPJ.0000000000200213); [PDF Table 3 and Methods](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa). [Complete report and exact calculation](../clinical-evidence/README.md).

## CO-02 — Placebo-cohort MRI changes were larger on a descriptive standardized scale
**Status: descriptive standardization of registry aggregates.**

At around one year in PIONEER KD, mean changes divided by the between-person SD of individual changes were −0.83 for thigh lean volume, −0.78 for total lean volume, −0.13 for two-minute walk and −0.12 for six-minute walk. Marginal intervals for imaging excluded zero; the walking intervals included zero. The six-minute mean change was −4.6 m (95% CI −20.7 to +11.5). These describe responsiveness in one selected placebo cohort, with approximations and multiple endpoints. Clinical relevance, repeatability and individual change correlations remain open.

## CO-03 — Published endpoint margins imply substantial MRI–walking overlap in PIONEER KD
**Status: arithmetic overlap bound and open question.**

Among 26 participants randomized to placebo, the final thigh MRI and day-360 six-minute walk each have 25 observations. They must share at least 24 and at most 25 participants. The exact usable, time-matched pairs require the underlying records. A within-person change-to-change association would help determine whether muscle-volume loss and walking change co-occur.

Sources for CO-02–03: [NCT06411912 registry results](https://clinicaltrials.gov/study/NCT06411912?tab=results), [protocol v11 §9.5](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=55), [EU study results](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download).

## CO-04 — Walking distance and walking-scale scores can disagree
**Status: exploratory reanalysis of public workbook; two implementations agreed.**

Nine participants had measured six-minute walks at baseline, six and twelve months. Four crossed three published distance deterioration thresholds (approximately 32–37 m) by twelve months; only two of those four worsened on the functional scale's walking item. The nine averaged −15.2 m across the year, with SD 60.4. A tenth participant in the workbook lacked follow-up distance, and five baseline enrollees were absent from this subset. The thresholds measure different constructs and are not validated as an individual clinical decision rule.

Sources: [Doreswamy et al.](https://doi.org/10.1371/journal.pdig.0001416), [supplemental workbook](https://doi.org/10.1371/journal.pdig.0001416.s001); [Zanovello et al.](https://doi.org/10.1007/s00415-026-14032-4); [test-retest study](https://doi.org/10.2340/16501977-2222).

## CO-05 — A one-point modified scale decline barely distinguished subtle deterioration
**Status: exploratory figure reconstruction.**

Among 80 visit intervals contributed by 44 people in Zanovello et al., a ≥1-point decline on the modified trunk-and-leg scale occurred in 15/34 intervals rated unchanged, 14/31 rated slightly worse and 12/15 rated much worse. The first two proportions are nearly identical. Repeated intervals from the same participants, small samples, and figure reconstruction limit inference. An independent one-interval-per-person table would test the finding.

Source: [Zanovello et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13427789/), Figure 1 and Table 2.

## CO-06 — Added value of an eight-second Timed Up and Go cutoff is unresolved
**Status: conditional reconstruction and mathematical bounds.**

In a 50-person ambulatory cohort followed over 12 weeks, 18 fell. Published sensitivity and specificity imply (if all had usable data) 12 of 18 fallers and 12 of 32 nonfallers above the cutoff. Margins for usual gait-aid use yield 52 possible joint tables. A rule that adds the timed test to aid use could identify zero to three additional fallers and zero to twelve additional nonfallers. The threshold was chosen in this cohort and needs independent validation.

Source: [NIH falls study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12195735/), Table 1 and Figure 1.

## CO-07 — Frequent falls remain common even under a conservative clinic-response assumption
**Status: arithmetic bounds.**

In a selected UK clinic group, 42 of 83 invited people reported at least monthly falls and 61 returned a questionnaire. If the 22 nonrespondents all did or did not fall monthly, the proportion among invited people lies between 50.6% and 77.1%. Selection and recall limit generalization.

Source: [UK falls survey](https://pmc.ncbi.nlm.nih.gov/articles/PMC13548335/).

## CO-08 — Swallowing speed and volume can look preserved despite observed dysfunction
**Status: exploratory table reanalysis.**

In a selected eight-person SBMA series with swallowing symptoms, endoscopy found moderate pharyngeal dysfunction in all eight. Six could swallow the maximum undivided 20 mL and exceeded the exploratory external 10 mL/s cutoff. The latter comes from a different neurological population. This small selected series cannot establish screening accuracy or pneumonia risk; it suggests why measurement modalities should remain distinct.

Source: [Dziewas et al.](https://doi.org/10.1002/hbm.20603), tabulated swallowing and endoscopic measures.

## CO-09 — Respiratory pressure curves may show change earlier than seated FVC
**Status: exploratory digitization of a small cohort.**

In nine men followed in Siena, at the third plotted annual visit average maximal expiratory pressure had declined approximately 21% versus 5% for inspiratory pressure and 6% for seated forced vital capacity, relative to the first plotted visit. Under an exploratory 20% relative-loss threshold, the group-average curves crossed at about years 3, 7 and 8 respectively. These are graphical group averages, not patient-level onset times or treatment/clinical thresholds.

Source: [Siena study](https://doi.org/10.3390/brainsci14111057), annual respiratory trajectory figure.

## CO-10 — Reported biomarker validation denominators matter
**Status: source clarification.**

The 2024 protein-biomarker study identified 40 concordant markers across discovery cohorts. Its separate UCL cohort comprised 12 cases and 12 controls, in which the panel measured only 13 of the 40; 10 of those differed at nominal p<.05. Reported mean AUC 0.94 referred to discovery data. A separate nine-case Nido cohort showed nominal differential abundance for all 40 proteins versus reused NIH/UCL discovery controls. This supplies an independent case sample, but not fully independent case-and-control validation. This detail is already reported in the source and clarifies the scope of independent validation.

Source: [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), Fig. 3 and cohort descriptions; [supplemental Figs. 1–2](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf).

## CO-11 — A cardiac guidance citation refers to a different imaging modality
**Status: primary-source citation reconciliation.**

The 2025 Canadian guideline cites a 2013 Padova series as negative cardiac MRI evidence. The original series describes ECG, Holter monitoring and echocardiography in 25 people, with normal ejection fraction in all, rather than cardiac MRI. The paper therefore cannot independently confirm a negative result using T1 mapping. This clarifies the evidence modality and does not establish clinical event risk.

Sources: [Querin et al.](https://doi.org/10.1111/ane.12140), [original PDF](https://www.research.unipd.it/retrieve/e14fb268-5d34-3de1-e053-1705fe0ac030/Acta%20Neurol%20Scand%202013%20Dec%20128%286%29%20e30-2.pdf); [Canadian guidance](https://doi.org/10.1503/cmaj.250180), p. E991.

## CO-12 — Any-ECG abnormality prevalence is distinct from Brugada-pattern prevalence
**Status: source denominator reconciliation.**

In the selected 144-person Japanese study, 70/144 had any ECG abnormality and 17/144 had a reported Brugada pattern. The 49% figure corresponds to any ECG abnormality. It cannot be used as Brugada-pattern prevalence or diagnosed Brugada syndrome. The data do not establish arrhythmic causation of reported deaths or an individual risk estimate.

Source: [Araki et al.](https://doi.org/10.1212/WNL.0000000000000434), [full study source](https://nagoya.repo.nii.ac.jp/record/18884/file_preview/k10703_thesis.pdf).

## CO-13 — Fatigue and other patient priorities have limited dedicated coverage on a functional scale
**Status: instrument content comparison.**

Six of 14 retained symptom themes in the PRISM study have no dedicated SBMAFRS item, including fatigue, pain and social satisfaction. Related broad domains appear in the SBMA Health Index; development cohorts may share participants. This is a content mapping, and responsiveness and independent validation require outcome studies.

Sources: [PRISM-SBMA](https://doi.org/10.1212/CPJ.0000000000200213); [SBMAFRS Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/); [SBMA Health Index domains](https://www.urmc.rochester.edu/chet/our-expertise/outcomes/spinal-bulbar-muscular-atrophy-health-index).

## Interpretation notes · 17 December 2026

- **CO-01.** The probability-ordered two-sided Fisher convention is a project assumption. For fatigue, distinguish the study total from the item denominator. See [method qualification](../clinical-evidence/README.md) and [PRISM Table 3](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa#page=6).
- **CO-05 and CO-09.** Repeated intervals from one participant can be correlated. Group trajectories cannot identify the order of change in individuals. [CO-05](../review-notes.md#co-05) · [CO-09](../review-notes.md#co-09)
- **CO-10.** The [reported discovery mean AUC](https://insight.jci.org/articles/view/176383) of 0.94 summarizes individual proteins. It gives no estimate of the out-of-sample accuracy of a combined 40-protein classifier. Check the [supplement, Figures 1–2](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf) and the controls used for each comparison.
- **CO-11.** The cited series does not establish which cardiac MRI findings, if any, were present. Trace any such claim to a study using that modality. [Citation check](../review-notes.md#co-11)
