# SBMA Open Research

**[Start here · SBMA research guide](research/sprints/20261231T185543Z/guide/README.md)　·　[Browse by question](research/sprints/20261231T185543Z/guide/library.md)　·　[Latest public work](https://github.com/magruder-tools/sbma-open-research/branches/all?query=research%2Fsprint-)　·　[Formal releases](https://github.com/magruder-tools/sbma-open-research/releases)**

The [1 January 2027 reading guide](research/sprints/20261231T185543Z/guide/README.md) covers the December release and later working analyses. It includes short notes for families, clinical teams and laboratory researchers. [See what changed and which results remain uncertain.](research/sprints/20261231T185543Z/guide/updates.md)

---

> [!IMPORTANT]
> **Before citing · 17 December 2026**
>
> Read the [corrections and open questions](research/review-notes.md) alongside the original snapshot. Three PRISM employment labels were corrected in a [separate transcription](research/prism-table-audit/rows-reviewed.csv). CRECKET lists a target of 45. The functional composite analysis does not establish a paired sample of 49. The [review register](research/review_register.jsonl) gives a source location, challenge and next check for each of the 57 IDs.

An independent research initiative supporting open, reproducible research into spinal and bulbar muscular atrophy (SBMA), also known as Kennedy's disease.

## Working supplement · 17 December 2026

[Read the biomarker and muscle RNA cross-checks](research/biomarker-cross-checks/README.md). The reported EDA2R–creatinine correlation changes direction between the NIH and UCL cohorts. The supplement includes eight exploratory notes, a follow-up to BP-02 and code to reproduce 17 aggregate tables. The 57-entry release below remains a separate snapshot.

## Research snapshot v0.4.0

**Current release:** [v0.4.0](https://github.com/magruder-tools/sbma-open-research/releases/tag/v0.4.0). All-version archive: [Zenodo concept DOI 10.5281/zenodo.24697868](https://doi.org/10.5281/zenodo.24697868). Prior verified archive: [v0.3.0 · DOI 10.5281/zenodo.24728354](https://zenodo.org/records/24728354).

**57 source-linked findings and research questions** across five research areas are available in the [research index](research/README.md), with five new evidence entries, selected reproducible scripts, and published source references. All findings are preliminary secondary research and open to independent scientific review.

This project examines publicly available research evidence, clinical outcomes, population data, and computational methods. Its goal is to make reproducible analyses and well-defined research questions accessible to the scientific community.

| Research area | Focus |
| --- | --- |
| Genetic evidence | Interpretation and reproducibility of population sequencing studies |
| Treatment evidence | Clinical trial and regulatory evidence reconciliation |
| Clinical outcomes | Walking, imaging, fatigue, falls, and patient-reported function |
| Health records | Disease classification and cohort ascertainment |
| Molecular evidence | Interpretation of published muscle research |
| Reproducible methods | Source-linked analyses, verification, and research tools |

Explore the [research index and priority questions](research/README.md), the [v0.4.0 release record](releases/v0.4.0.md), and [reproducibility methods](research/methods/README.md). See the [correction history](CHANGELOG.md) for versioned updates.

## What's new in v0.4.0

- [Natural-history functional score missingness](research/natural-history-missingness/README.md): exact range-bounded cohort and paired-change contrasts for the 73-person observational study.
- [Patient-priority coverage](research/patient-priority-coverage/README.md): two independent AI-assisted mappings identify six selected symptom themes without explicit functional-rating items; patient-reported measure concept correspondence and conditional overlap bounds.
- [Exercise pilot reproducibility](research/exercise-pilot-audit/README.md): conditional count and rounded-statistic compatibility assessment, not a controlled-effect estimate or exercise recommendation.
- [Survey participation and ascertainment](research/participation-survey-audit/README.md): invitation-frame bounds and an exhaustive item-denominator reconciliation of stated willingness.
- [Urinary biomarker evidence](research/urinary-biomarker-audit/README.md): distinguishes group trends, prospective and concurrent associations; assesses multiplicity and ratio interpretation.

See [v0.3.0](releases/v0.3.0.md), [v0.2.0](releases/v0.2.0.md) and the [machine-readable register](research/evidence_index.csv) for earlier findings and their source links.

## Research strategy

A substantial share of effort is directed to reproducible secondary analysis of existing studies, while maintaining active work across genetics, diagnosis, treatment evidence, molecular literature, natural history, and methodological verification. See the [research portfolio and workflow](research/portfolio.md).

## Research integrity

This project is independently maintained and uses AI-assisted discovery, coding, analysis, and drafting. Released reports will describe their methods, primary sources, verification status, limitations, and AI assistance. Exploratory analyses require further validation before they can establish clinical or biological conclusions.

This repository is a research resource. Scientists, clinicians, and data stewards are invited to raise focused source clarifications, counterevidence, or independent reproducibility checks through [GitHub Issues](https://github.com/magruder-tools/sbma-open-research/issues).

## Cite and contribute

See [CITATION.cff](CITATION.cff) for project citation metadata and [CONTRIBUTING.md](CONTRIBUTING.md) for how to contribute. The [project concept DOI](https://doi.org/10.5281/zenodo.24697868) identifies the versioned Zenodo collection. Cite a specific archived version for a fixed snapshot. The inaugural release is [DOI 10.5281/zenodo.24697869](https://zenodo.org/records/24697869).

## Inspiration

This project draws methodological inspiration from the [Linitis Plastica Research Foundation](https://curelinitisplastica.org/), particularly its source-linked literature review, independent checking and transparent reporting of negative findings. The associated [r/accelerate community discussion](https://www.reddit.com/r/accelerate/comments/1y83hyk/my_uncle_was_diagnosed_with_a_rare_stomach_cancer/) also helped inspire the open research approach. These are acknowledgments of inspiration for the research process. SBMA Open Research is independently maintained, and its scientific conclusions must be grounded in SBMA evidence.
