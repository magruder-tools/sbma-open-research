# Reproducibility, evidence provenance and research operations

The [17 December review](../review-notes.md#reproduce-the-checks) includes an offline verifier, a rerun of 15 programs on temporary copies and a separate check of public mouse expression data. Read the [field guide](evidence_index_README.md) before importing results. Historical checksum files remain in place, including five entries sensitive to line endings.

SBMA Open Research · v0.4.0 · 1 December 2026

These are preliminary secondary analyses and research questions. Evidence labels are defined in the [index](../README.md). Sources are public, and no participant-level clinical files are redistributed.

## RM-01 — Clinical literature counts should distinguish source records from independent cohorts

The evidence work tracks publications, trial registrations, regulatory documents, and distinct recruitment families separately. Repeated publications, extension studies, reused controls and overlapping registry sites should not be counted as independent observations. Examples are the Japanese leuprorelin extension (TE-03), genotype frequencies from overlapping biobank source datasets (GE-05), and biomarker discovery-versus-validation cohorts (CO-10).

## RM-02 — Preserve negative and uncertain results

Report aggregate estimates and their uncertainty, missing or conflicting denominators, inaccessible supporting information, and null or incompatible markers. The project welcomes alternative explanations and corrections. Source-based confirmation and duplicate computations increase confidence in arithmetic and extraction; independently recruited samples are needed for scientific replication.

## RM-03 — Recompute selected published aggregate arithmetic

The accompanying `recompute_aggregates.py` runs locally with standard-library Python. The script uses transcribed public summary inputs cited in the reports. It regenerates selected arithmetic and combinatorial bounds, rather than reproducing all figure extraction, model fitting, or source-database workflows. See the results CSV and individual report status labels.

## Release provenance

Substantial AI assistance was used for source retrieval, synthesis, drafting, coding and calculation. The figures presented here are selected from documented secondary research and remain open to expert review. This initial snapshot consolidates the reviewable findings currently documented across major research themes. It does not contain private working notes, original correspondences, unreviewed raw archives, clinical participant records, or copyrighted source PDFs.

Open research is cumulative: retain previous versions, mark corrections with an evidence ID and link to the superseding version. The first public release provides questions and results that can be independently checked rather than claiming a therapeutic breakthrough.

## RM-04 — Generate a claim-level evidence register

See the [schema and instructions](evidence_index_README.md) and [generated CSV](../evidence_index.csv). The register exposes the source and artifact coverage of every numbered research entry while preserving the distinction between a source-linked claim and a reproduced workflow.

## RM-05 — Quantify identification and precision limits

New reports on [sleep outcomes](../sleep-outcomes/README.md), [clinical ascertainment](../clinical-ascertainment/README.md), [PRISM table consistency](../prism-table-audit/README.md) and [trial endpoint precision](../pioneer-endpoint-audit/README.md) report sample-specific uncertainty, logical bounds under explicit missingness and denominator assumptions, and distinctions between trial estimands. All use aggregate published values.

The v0.3.0 [functional-composite audit](../functional-composite-audit/README.md), [BVS857 missingness](../bvs857-missingness-audit/README.md) and [certificate-holder demography](../japan-certificate-demography/README.md) extend these methods with rounding-aware compatibility regions, hypothetical point-contrast sensitivity, and descriptive counterfactual decomposition.

The v0.4.0 reports extend aggregate missingness bounds, source-statistic rounding compatibility, concept crosswalks, finite invitation-frame bounds and biomarker correlation/multiplicity sensitivity. See the [research index](../README.md) for precise assumptions and reproduction files.
