# Reproducibility, evidence provenance and research operations

SBMA Open Research · v0.1.0 · 30 November 2026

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
