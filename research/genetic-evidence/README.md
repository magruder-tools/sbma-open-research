# Genetic evidence, prevalence and repeat measurement

SBMA Open Research · v0.1.0 · 30 November 2026

These are preliminary secondary analyses and research questions. Evidence labels are defined in the [index](../README.md). Sources are public; no individual-level clinical data are redistributed. Numerical source checks and computational agreement do not establish independent clinical or biological replication.

## GE-01 — Population sequencing methods report substantially different expansion frequencies
**Status: aggregate source comparison.**

Pounraja et al., brain and disease repeat-expansion study, report the following UK Biobank counts in supplementary Tables 12 (exome) and 4 (genome), at the stated ≥38 cutoff and corresponding reported carrier category.

| Study ancestry | Exome positives / eligible | Genome positives / eligible | Frequency ratio |
| --- | ---: | ---: | ---: |
| European | 5,624 / 429,577 | 277 / 428,619 | 20.26 |
| African | 51 / 9,124 | 3 / 8,936 | 16.65 |
| Admixed American | 15 / 835 | 2 / 826 | 7.42 |
| South Asian | 146 / 9,726 | 5 / 9,744 | 29.25 |

Different participants pass each analysis filter, and the source categories require careful sex/ploidy interpretation. These are reported expansion calls, not diagnosed cases or a paired accuracy estimate. The published review already notes a distribution shift and discusses possible reference definitions. A same-person cross-tabulation would distinguish missingness from conflicting calls.

## GE-02 — A two-repeat threshold change cannot explain the whole marginal gap
**Status: arithmetic bound.**

Holding the European exome criterion fixed, the sum of the reported genome rows at cutoffs 36 and 38 is at most 991 / 428,619. This conservative upper bound still leaves at least a 5.66-fold exome/genome frequency ratio. It is not an estimate of the effect of harmonizing the two workflows. Different input denominators and count conventions remain important.

Sources for GE-01–02: [Pounraja et al.](https://doi.org/10.1038/s41586-026-10345-6), [supplementary Tables 4, 11, 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM3_ESM.zip), [published peer review](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM4_ESM.pdf), pp. 18–19.

## GE-03 — A high overall correlation can obscure disagreement at the disease-associated cutoff
**Status: exploratory figure reconstruction; independently reread within the project.**

In Sasako et al., the reported correlation between exome and genome CAG size was 0.95 across 75,158 men. Figure 2B contains at least 11 distinct points with a genome result ≥38 and exome result <38, six in the reverse direction, and eight positive by both. Multiple individuals can occupy one point. Given 22 genome positives in the full genome sample, the fraction of paired genome positives below 38 on exome lies between 50.0% and 63.6%, conditional on the plotted points and margins. This does not identify which method is accurate.

Source: [Sasako et al.](https://doi.org/10.1210/clinem/dgae302), Figure 2B and Table 1. [Figure](https://pmc-oa-opendata.s3.amazonaws.com/PMC11570371.1/dgae302f2.jpg).

## GE-04 — Validation at exactly 38 repeats merits confirmation
**Status: source audit and open question.**

Two selected published PCR benchmarking tables do not contain a numerically sized reference allele at exactly 38. The 2023 validation table includes three at 37 and six at 39; one PCR 37 was read as 39 after visual review. In the 2024 population data 21 of 47 reported qualifying calls were at 38. The source comparison is limited to these tables; it does not imply that clinical testing criteria are inaccurate.

Sources: [Zanovello et al.](https://doi.org/10.1093/brain/awad050), Tables S1/S3; [Ibañez et al.](https://doi.org/10.1038/s41591-024-03190-5), Tables S3/S7/S9.

## GE-05 — Expansion frequency and clinical disease prevalence need separate denominators
**Status: aggregate source check.**

Ibañez et al. Table S7 reports 13 of 33,290 male genomes with an AR expansion, approximately 1 in 2,561; that is a locus-specific genetic frequency in sampled genomes. Zanovello et al. reports 10 of 30,820 male genomes and a separate age-dependent symptomatic prevalence model of about 1 in 6,887 males. Both analyses include the 100,000 Genomes Project; their exact participant overlap is unresolved. Neither genetic frequency can be combined with a diagnosed prevalence estimate to infer penetrance.

Sources: [Ibañez et al.](https://doi.org/10.1038/s41591-024-03190-5), supplement Table S7; [Zanovello et al.](https://doi.org/10.1093/brain/awad050), Table 1 and model.

## Research questions

- Can the underlying biobank report matched aggregate calls by workflow and sex, separating missing and quality-filtered records?
- How well do calls near the cutoff agree with independent reference sizing?
- What is the calibration against independently ascertained clinical outcomes?

## Interpretation notes · 17 December 2026

The different eligible totals in GE-01 cannot reveal the extent of participant overlap, paired discordance or which assay is more accurate. The 5.66-fold bound in GE-02 applies to one threshold exercise with the exome criterion fixed. Comparing harmonized workflows would require paired classifications and consistent allele, sex and eligibility rules. [GE-01](../review-notes.md#ge-01) · [GE-02](../review-notes.md#ge-02) · [Boundary validation request](../review-notes.md#ge-04)
