# Research index

> [!IMPORTANT]
> **17 December 2026 · Read before using the snapshot**
>
> The [review notes](review-notes.md) flag 13 questions for clarification and provide a next check for every ID. Use [reviewed labels](prism-table-audit/rows-reviewed.csv) for CO-16. For CO-17, 49 is an arithmetic possibility under a continuous model. The paired counts remain unresolved. For TE-10, 45 is the enrollment target.
>
> For automated use, join [review_register.jsonl](review_register.jsonl) to [evidence_index.csv](evidence_index.csv) by ID using the [field guide](methods/evidence_index_README.md).

## Working supplement · 17 December 2026

[Read the biomarker and muscle RNA cross-checks](biomarker-cross-checks/README.md). The reported EDA2R–creatinine correlation changes direction between the NIH and UCL cohorts. The supplement includes eight exploratory notes, a follow-up to BP-02 and code to reproduce 17 aggregate tables. The 57-entry release below remains a separate snapshot.

## Research snapshot v0.4.0 · 1 December 2026

57 source-linked research findings and open questions across five domains, with a separate reproducibility workbench. This is an evolving public secondary-research collection. No external scientific review has been documented. Independent review is invited.

| Evidence area | Findings | Report |
| --- | ---: | --- |
| Genetic evidence | 5 | [Sequencing, repeat sizing and prevalence](genetic-evidence/README.md) |
| Treatment evidence | 13 | [Trials, regulatory evidence and outcome interpretation](treatment-evidence/README.md) · [PIONEER precision](pioneer-endpoint-audit/README.md) · [BVS857 missingness](bvs857-missingness-audit/README.md) · [exercise pilot](exercise-pilot-audit/README.md) |
| Clinical outcomes | 19 | [Walking, imaging, fatigue, falls, swallowing and other measures](clinical-outcomes/README.md) · [sleep](sleep-outcomes/README.md) · [PRISM audit](prism-table-audit/README.md) · [functional composite](functional-composite-audit/README.md) · [natural history](natural-history-missingness/README.md) · [patient-priority coverage](patient-priority-coverage/README.md) |
| Diagnostic evidence | 11 | [Case-finding, diagnostic delay and population records](diagnostic-evidence/README.md) · [clinical ascertainment](clinical-ascertainment/README.md) · [Japan demography](japan-certificate-demography/README.md) · [survey participation](participation-survey-audit/README.md) |
| Molecular evidence | 9 | [Published muscle data, model differences and open questions](molecular-evidence/README.md) · [urinary biomarker](urinary-biomarker-audit/README.md) |
| Reproducible methods | — | [Assumptions, selected computations and evidence provenance](methods/README.md) |

Browse the [claim-by-claim evidence register](evidence_index.csv) ([schema and regeneration](methods/evidence_index_README.md)). The register contains 57 entries, 145 per-entry source URL references, and selected computation or extraction artifacts for 31 entries. It is not a list of validated clinical discoveries.

The [research portfolio and workflow](portfolio.md) defines the continuing balance between new secondary analyses and the other active research tracks.

## Start with these questions

- **CO-18:** How much does missing follow-up alter the identifiable natural-history functional decline?
- **CO-19:** What patient-important symptom domains are not explicitly scored by the functional rating scale?
- **TE-13:** Can endpoint counts, test definitions and printed fitness summaries be reconciled?
- **DE-11:** What invitation and item denominators support research participation comparisons?
- **ME-09:** Does a reported group biomarker trend track within-person progression?

- **CO-17:** Does the functional-composite analysis use 49 rather than 54 paired observations, or a different SE/SRM definition?
- **DE-10:** Can administrative certificate capture, eligibility or coverage explain increasing certificate-holder ratios?
- **TE-12:** How do MRI availability and baseline-adjusted estimands affect interpretation of the BVS857 trial?

- **CO-16:** Can the three flagged PRISM count–percentage pairs be reconciled with the original response denominators?
- **TE-11:** What confidence interval corresponds to the primary adjusted PIONEER MRI estimand?
- **DE-08/09:** How much do modality and phenotype definitions change who is counted?
- **CO-14/15:** Can joint respiratory-status and matched comparison data resolve the aggregate uncertainty?
- **GE-01/03:** Why do two sequencing workflows produce substantially different expansion calls at the stated threshold? What is the matched agreement near the threshold?
- **TE-01/03:** How should later randomized results and reused participants change interpretation of early and long-term leuprorelin evidence?
- **CO-01:** Can the original fatigue subgroup p-values be reconciled with the published proportions and statistical method?
- **CO-02/03:** Does the person who loses thigh muscle volume also lose walking ability in an existing placebo cohort?
- **DE-01/03:** Could validated native diagnostic codes provide a larger, more representative clinical cohort?
- **ME-01/03/04:** What does persistent RNA expression following AR lowering indicate in relation to existing structural and functional observations?

## Interpreting the status labels

- **Source audit / comparison:** Reconciles reported results, definitions or source metadata. Its substantive interpretation depends on the original sources.
- **Arithmetic bound / aggregate calculation:** Calculates a deterministic result within explicit published-denominator and definition assumptions.
- **Exploratory reanalysis / reconstruction:** Uses published summary tables, figures or public datasets; selected samples and model assumptions limit transfer.
- **Unresolved / open question:** Evidence is incomplete or contradictory and needs clarification. Absence of a publicly discoverable result does not establish a null finding.

A second implementation agreeing on the same inputs shows computational reproducibility, not independent clinical or biological replication. The original evidence sources, methods, uncertainties and correction opportunities are provided in each report. All items are preliminary secondary research, not individual medical advice.

## Included reproducibility materials

- [Focused fatigue/leuprorelin report](clinical-evidence/README.md) includes runnable [exact Fisher calculation](clinical-evidence/prism_fatigue_check.py), [results](clinical-evidence/prism_fatigue_results.csv) and [source comparison](clinical-evidence/leuprorelin_source_comparison.csv).
- [Aggregate calculation script](methods/recompute_aggregates.py) and [33 output rows](methods/aggregate_results.csv) reproduce selected arithmetic and bounds using documented public inputs.
- [New analysis validation priorities](validation-priorities.md) and [release record](../releases/v0.4.0.md) and [correction log](../CHANGELOG.md).
