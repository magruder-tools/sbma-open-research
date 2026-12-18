# RGMA and ART3 are associated with functional scores in two ALS cohorts

AI-assisted and preliminary. The screen is post hoc. These are additional analyses of published model summaries, with no new participants. Times are UTC on 18 December 2026.

**Decision for an SBMA biomarker study.** Include ALS as a disease comparator for circulating RGMA and ART3. The evidence extends beyond case–control overlap. Both proteins are lower in ALS plasma, and lower readings accompany poorer functional scores in two ALS cohorts. Disease progression, muscle loss and denervation remain plausible explanations for a blood signal in SBMA. Confirmation would require measuring the proteins on a common, sensitive assay and comparing changes within people over time.

## P20 · Which SBMA proteins also have functional evidence in ALS?

**First result 02:30:03.** Dergai et al. emphasize ART3 among plasma progression markers. Their Supplemental Table S2 also gives a strong signal for RGMA. For the three assays below, the left and right values in each pair are discovery and replication. The case coefficients are differences in log₂ SOMAmer intensity. Score coefficients are changes in log₂ intensity per one-point increase on the ALS Functional Rating Scale–Revised (ALSFRS-R). Higher scores indicate better function. The q columns give the authors' adjusted P values.

| Protein and S2 row | ALS versus control | Case q | ALSFRS-R coefficient | Score q |
|---|---:|---:|---:|---:|
| RGMA 66 | −0.202, −0.226 | 2.09×10⁻¹⁰, 0.013 | +0.011, +0.014 | 5.99×10⁻¹¹, 0.000174 |
| ART3 15 | −0.642, −0.669 | 6.33×10⁻²³, 0.000408 | +0.023, +0.027 | 7.02×10⁻¹⁴, 0.00000491 |
| ART3 14 | −0.541, −0.653 | 1.47×10⁻²⁴, 0.000341 | +0.022, +0.016 | 1.10×10⁻¹³, 0.058 |

The first-visit-only limma analysis in the discovery cohort also finds lower levels for all three assays. For RGMA the first-visit difference is −0.170 (q = 9.89×10⁻⁷). In cerebrospinal fluid, all case and score q values for these three assays are at least 0.81. Plasma and CSF participants overlap and the CSF samples are smaller. Absence of a detected CSF association does not establish an exclusively peripheral source.

**Screen.** Of 7,287 available assay rows, 115 give concordant case–control associations with q < 0.05 in both cohorts and 63 give concordant score associations at that threshold. Requiring both, with better function corresponding to the direction seen in controls, leaves 22. All 22 also have a discovery time trend in the disease direction at q < 0.05. The forecast of fewer than 15 such assays failed. Twenty still pass when requiring a first-visit case association too. The separate q thresholds do not guarantee a joint false-discovery rate.

Of the 40 SBMA proteins, 31 exact gene labels appear across 35 assays. Seventeen of 35 replicate case direction in ALS, three replicate the score association, and only **RGMA seq.5483.1 and ART3 seq.7970.315** pass all five criteria. Including the additional dual-target GDF11/MSTN reagent leaves this pair unchanged. One of the two ART3 reagents misses the score cutoff. Changing the cutoff to 0.01 leaves only the stronger ART3 assay among the matches. At 0.025 both pass. See [screen counts](results/threshold_counts.csv), [assay matches](results/matched_assays.csv), [coverage](results/coverage.csv) and [source coefficients](results/focal_source.csv).

**Interpretation limits.** The mixed models use an ALSFRS-R score as a predictor of protein abundance. Unless the score is separated into person means and deviations from those means, a coefficient can mix differences between people and changes within a person. Random intercepts and slopes alone do not make that separation. The models do not prove prediction of future decline. The discovery time coefficients for the two focal reagents are negative, with q < 3×10⁻⁹. The codebook and supplementary methods say years, while the Supplemental Figure S5 axis says one month and the caption says one year. The ART3 values near −0.020 and −0.016 align with the plotted scale. We do not annualize these coefficients.

**Current impact 5/10, potential 7/10.** High confidence in the extracted associations, limited confidence about transfer to SBMA. A useful next test would pair a common-assay disease comparison with separate estimates for between-person severity, within-person change and baseline prediction in SBMA. The difference matters because most NIH SBMA case readings for these two proteins could fall below a shared assay threshold under the [P14 analysis](../assay/README.md). Ask for detection fractions and precision by group before comparing slopes. The assays here use aptamers and can recognize different molecular forms from antibody-based assays.

## P21 · How robust is the score association to multiplicity?

**First calculation 02:31:29.** This is an exploratory sensitivity analysis after seeing both score associations. A simple check uses the larger of each pair of adjusted P values as an upper bound on the larger raw P, provided the reported adjustments do not reduce raw P values. Allowing 10% upward rounding slack and multiplying by 36 assays, including the dual-target reagent, gives upper bounds of **0.00690 for RGMA and 0.000195 for ART3** on the replicated score test. Multiplying again by six for three endpoint groupings and two directions gives bounds 0.0414 and 0.00117. This checks the family motivated by the published SBMA panel.

A stronger, conditional calculation checks all 7,288 assays mentioned in the paper. It requires the published values in each plasma endpoint column to be ordinary Benjamini–Hochberg (BH) adjustments over all 7,287 or 7,288 assays. The article names BH for the case comparison, and the supplement describes BH adjustment. The exact per-column family and software calls for the score models could not be verified. The table has 7,287 unique assay IDs and 6,400 distinct UniProt labels, one fewer of each than the paper's counts. No omitted test is treated as negative.

For raw P values sorted in increasing order, the ordinary BH value at rank i is the minimum of m Pⱼ / j over j ≥ i. For qᵢ < 1 let j attain the minimum. Then Pᵢ ≤ Pⱼ = j qᵢ / m. All q values through j are at most qᵢ. Thus if K is an upper bound on the number of q values no larger than qᵢ,

    Pᵢ ≤ qᵢ K / m.

The code allows each adjusted value to range from 90% to 110% of its published value. It counts every lower endpoint no larger than the target upper endpoint, includes ties, adds one possible omitted assay, uses 7,287 as the lower bound on m, and uses 7,288 for the final Bonferroni multiplier. For q = 1 the trivial upper bound applies. It verifies the inequality against known artificial P vectors with ties, plateaus and one hidden value.

Requiring a nonzero effect in **each** cohort gives an intersection–union test. Under the null at least one comparison has no effect, so the larger raw P controls the probability of a false joint claim. No independent-cohort assumption is needed for this inequality. The directions of the estimates are inspected separately.

| Two-cohort score test | Replication q ceiling | K ceiling | Replication raw P upper bound | Worse raw P × 7,288 | Further × 6 |
|---|---:|---:|---:|---:|---:|
| RGMA seq.5483.1 | 0.0001914 | 25 | 6.57×10⁻⁷ | 0.00479 | 0.0288 |
| ART3 seq.7970.315 | 0.000005401 | 13 | 9.64×10⁻⁹ | 0.0000703 | 0.000422 |

Allowing true q between half and twice the printed value, the bounds before the extra factor of six remain below 0.0101 and 0.000168. Requiring **all five** outcomes is harder. Only ART3 seq.7970.315 and TNNT2 have five-outcome bounds below 0.05 at the 10% slack setting after the whole-assay multiplier. The stronger ART3 reagent gives 0.00943, rising to 0.0566 after the extra factor of six. RGMA fails that all-five whole-assay test because of replication case status. These are upper bounds. Failure of a bound to clear 0.05 does not establish a null result. Extra multipliers test specific choices and cannot account for every post hoc decision made during the investigation.

**Current impact 4/10.** High confidence in the conditional mathematics and moderate confidence in applying the whole-table BH assumption. The immediate use is prioritizing an independent score analysis. Obtain the unadjusted score P values, exact adjustment families and model specification to remove the remaining numerical assumption. See [rank ceilings](results/focal_ranks.csv), [focal bounds](results/focal_bounds.csv) and [counts](results/bound_counts.csv).

## Sources and replay

- [Dergai et al., Annals of Neurology, 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC12894501/), Table 1, Statistical Analysis, Results on plasma monitoring markers and replication. The discovery sites are Miami CRiALS, PGB1 and TRIAL READY, with plasma from 157 ALS cases and 163 controls after QC, including 132 cases with longitudinal data. Replication used NEALS repository studies and additional controls, with 80 ALS cases, 28 controls and 37 cases with longitudinal plasma. These are the study-level sample counts. The table does not give per-assay counts. Baseline age differed by about 12 years between groups in both cohorts. Case comparisons adjusted for age, sex, plate and hemoglobin. The investigators' [2025 preprint](https://doi.org/10.1101/2025.04.23.25326161) represents the same paper.
- [Dergai supplement ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC12894501.1/ANA-99-393-s001.zip), inspected directly. The internal file `Suppl Table S2 (9-24-25).xlsx`, worksheet `Table S2`, gives headers in rows 4–8, data in rows 9–7295, gene labels in C, discovery plasma coefficients/q in F:K, limma in L:O, replication plasma in X:AA, CSF in P:W and AB:AE. The worksheet `Table S2 Codebook` defines the variables. In the supplementary PDF see methods p. 2, Figure S3, Figure S4 and S5 caption/plot on PDF pages 13–14.
- [Tebbenkamp et al., JCI Insight, 2024](https://insight.jci.org/articles/view/176383), [supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx). The NIH protein names in Fig4 columns A:B define the 40. The case–control signs are checked at both sites in Fig2 B.D+Fig3 columns A:C. The 40 targets were selected in this study, which is separate from the ALS score analysis.
- Closest earlier evidence includes [Chia et al., Nature Medicine 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12532604/), Table 1, and [the Global Neurodegeneration Proteomics Consortium](https://pmc.ncbi.nlm.nih.gov/articles/PMC12353841/), Figure 1d and accompanying text on lower ALS levels of both targets. Case–control overlap with ALS was already known. The independent question here is whether functional associations also survive scrutiny.

Run with Python 3.12, pandas 2.2.3, numpy 2.3.5, scipy 1.17.0 and openpyxl 3.1.5. Download the original SBMA workbook and the Dergai ZIP separately, then run

    python analyze.py /path/to/jci.insight.176383.sdval.xlsx /path/to/ANA-99-393-s001.zip /path/to/new-results

The [code](analyze.py) checks SHA-256 of the SBMA workbook and the S2 file inside the ZIP and saves only aggregate summaries. All results are conditional on the source analyses and excluded records. No participant measurements are required.
