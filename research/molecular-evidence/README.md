# Molecular evidence and interpretation

SBMA Open Research · v0.1.0 · 30 November 2026

These are preliminary secondary analyses and research questions. Evidence labels are defined in the [index](../README.md). Sources are public, and no participant-level clinical files are redistributed.

## ME-01 — Eda2r RNA remains elevated after AR lowering in one late-stage mouse cohort
**Status: descriptive public-data reanalysis; independently recomputed within project.**

In the published GSE305395 52-week AR113Q tibialis anterior cohort (four mice per group), treated mutant Ar RNA was roughly one-tenth of untreated mutant levels, and Eda2r RNA remained approximately 2.2–3.0 times wild-type levels across two normalization methods. The treated-versus-untreated disease comparison varies by normalization. All four treated mice had Eda2r above all four controls. Gene expression alone does not establish pathway activity, ongoing tissue damage, or functional rescue.

## ME-02 — Classic atrophy-associated expression markers are inconclusive
**Status: descriptive comparison and explicit uncertainty.**

The pre-existing RNA comparison found Fbxo32 lower than wild type in untreated 52-week mice; Trim63 changed direction across normalizations. Nfkb2 and Map3k14 remained elevated relative to wild type; Relb's relation to wild type after treatment depended on normalization. These results do not demonstrate persistence of a specific protein-signaling program.

Sources for ME-01–02: [Kuo et al.](https://doi.org/10.1172/jci.insight.203215), [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) and the supplementary expression results.

## ME-03 — A residual expression pattern is compatible with a broader muscle response
**Status: exploratory cross-study reanalysis, not independent SBMA biological replication.**

A published non-SBMA chronic denervation expression pattern was examined in the disease cohort using a fixed analysis; the pattern remained elevated after AR lowering and was also observed, with overlapping distributions, in an unrelated unloading study. Its specificity to SBMA remains unsupported. The small sample and distinct experimental contexts limit causal interpretation.

Sources: [Ehmsen et al.](https://doi.org/10.1038/s41597-019-0185-4); [Henze et al.](https://doi.org/10.1038/s41536-024-00353-3); [Kuo et al.](https://doi.org/10.1172/jci.insight.203215); [Tsitkanou et al.](https://doi.org/10.1152/ajpcell.00352.2023).

## ME-04 — Structural nerve-junction recovery and residual RNA are reported in related studies
**Status: cross-source comparison; matched-specimen relationship unresolved.**

In a related published 52-week histology study, fully innervated junction counts were 230/300 control, 121/300 diseased vehicle, and 228/300 diseased treated. Junctions were pooled within animals and are not independent subjects. Grip-strength rescue was inconclusive. The expression samples cannot be matched to the histology animals using the published records. An aggregate same-animal association, if the relevant measurements exist, would clarify the interpretation.

Source: [Lee et al.](https://www.jci.org/articles/view/182955), Figures 3–4; [Kuo et al.](https://doi.org/10.1172/jci.insight.203215).

## ME-05 — Earlier work narrows the claim of novelty
**Status: prior-art and model-context review.**

A September 2026 preprint already reports involvement of the EDA2R-associated pathway in SBMA. An earlier mouse study included Eda2r among its reported rescued genes in a different treated model context. The late-stage residual RNA observation therefore raises a narrower treatment-response question; it is not the discovery of EDA2R as a target. Differences in tissue, age, cohort and measured endpoint limit comparison. The earlier deposited sample labels and paper description also require reconciliation.

Sources: [Grafton et al., preprint](https://doi.org/10.64898/2026.09.29.755413), [Giorgetti et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5076565/), Figure 6 and [Supplement S1](https://ars.els-cdn.com/content/image/1-s2.0-S2211124716311809-mmc2.xlsx), row 62.

## ME-06 — Human cell-line count differs from independent donor count in one dataset
**Status: study-design correction.**

In GSE142612, the apparent four affected and four control lines represent four affected people and at most three healthy donor groups, because two control lines are reported clones from one donor. Another deposited label does not exactly match the published identifier and requires clarification. Treating all libraries as independently recruited people would inflate sample size. Sensitivity to donor and sample fraction restricts biological generalization.

Sources: [Onodera et al.](https://doi.org/10.1186/s13041-020-0561-1), Table 1; [GSE142612](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142612).

## Open questions

Does the residual transcriptional response represent ongoing functional damage, a broader tissue response, or an unresolved change in sampled cell composition? Which observations generalize across genuinely independent biological cohorts and human data?

## ME-07 — Earlier broad NMRK2 and SLN hypotheses have been weakened
**Status: exploratory negative/mixed cross-model evidence.**

Earlier screening suggested changes in these genes, but expression varies by model, tissue, stage and control design. Human induced-muscle dataset GSE297069 contains two affected and two control donor lines despite its 24 culture libraries; NMRK2 and EDA2R responses were heterogeneous. SLN also varied across mouse and comparator contexts. Universal or disease-exclusive signatures cannot be inferred from these datasets. Retain the questions for systematic, independent validation rather than interpreting them as clinical biomarkers.

Sources: [GSE297069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297069); [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395); [Kuo et al.](https://doi.org/10.1172/jci.insight.203215).

## ME-08 — An early expression dataset has limited independent biological and batch information
**Status: study-design audit.**

GSE220080 has four control and three affected mouse samples in the focused comparison. Array-chip identifiers appear partly confounded with group, and source filtering affects which probes can be observed. Report this as a descriptive comparison; apparent agreement across models is not independent replication or a calibrated estimate.

Source: [GSE220080](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE220080).

## Interpretation notes · 17 December 2026

For **ME-01 and ME-02**, the comparator for the higher Eda2r finding is wild type. In the [52-week mouse muscle data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) from [Kuo et al.](https://doi.org/10.1172/jci.insight.203215), the treated-mutant to wild-type ratios are approximately 3.001 and 2.228 under counts per million and median-ratio scaling, respectively. Against mutant vehicle, the corresponding ratios are 0.929 and 1.104. The apparent direction therefore depends on normalization. The [authors’ Supplemental Table 4](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx), ASO vs. vehicle sheet, row 8894, reports log2 fold change +0.142 and adjusted P ≈ 0.516. These estimates leave the treatment effect uncertain. No inference of pathway activity or human benefit follows.

The [recheck script](recheck_counts.py) uses four animals per group. See [input files and instructions](../review-notes.md#mouse-expression-check) to repeat the comparison. For other entries, check [prior work before proposing novelty](../review-notes.md#me-05) and [donor identities before counting clones](../review-notes.md#me-06).
