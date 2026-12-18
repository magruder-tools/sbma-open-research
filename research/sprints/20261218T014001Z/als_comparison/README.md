# Falling blood RGMA has a cross-disease explanation worth testing

AI-assisted exploratory reanalysis of published summaries. Times are UTC on 18 December 2026. P22 follows the [two-cohort SomaScan analysis](../als_progression/README.md). P23 returns to the original SBMA figure. No studies here show that changing RGMA improves outcomes.

**Why it matters for SBMA.** Blood RGMA could reflect a process shared with ALS. Its lower level in cases, association with function, and downward time trend all have ALS counterparts. Investigators can use an ALS comparison group to determine whether an SBMA marker adds information beyond shared denervation or muscle loss. A blood result cannot by itself tell us whether a signaling pathway in the nervous system is more or less active.

## P22 · An overlooked time trend in an independent Swedish cohort

**First observation 02:34:16, analysis 02:43:27.** In the Swedish ALSrisc study, the authors correctly report that no longitudinal plasma coefficient passes their panel-wide false discovery rate threshold. The underlying table puts RGMA **second of 363 listed plasma proteins** by raw P. It has a negative coefficient, P = 0.000457, adjusted P = 0.0801. The reported estimate is −0.02 with 95% interval −0.03 to −0.01 in a model of control-standardized plasma levels. Samples were collected annually for up to three years. I could not establish the unit of the time coefficient.

The separate Dergai discovery cohort also has a negative RGMA time coefficient. These case-only time models use different assay technologies, source populations, covariates and possibly time units. The comparison therefore concerns direction and statistical support. It does not estimate a common rate.

| Exact SBMA marker in the Swedish plasma table | Swedish rank | Swedish raw P | Swedish adjusted P | Dergai time direction | Two-study bound × 40 |
|---|---:|---:|---:|---|---:|
| RGMA | 2 | 0.000457 | 0.0801 | Falling | 0.01828 |
| MSTN | 15 | 0.00535 | 0.120 | Falling, reagent dependent | 0.214 |
| EDA2R | 27 | 0.00937 | 0.128 | Rising | 0.375 |
| PHOSPHO1 | 157 | 0.250 | 0.578 | Rising, weak | 1 |
| MB | 240 | 0.518 | 0.784 | Falling, weak | 1 |

**Calculation and selection.** Of 40 SBMA markers, five match the Swedish table by exact name. Use the SBMA case–control direction as the hypothesized direction of change in ALS. For each matching Dergai reagent use the reported two-sided adjusted P as an upper bound on raw P, or one if its direction disagrees. For MSTN, take the smaller value times two across the two single-target reagents. For Sweden use its raw two-sided P given agreement, or one otherwise. The larger resulting value tests whether both cohorts show change in the specified direction. Under the null that at least one effect is absent or in the opposite direction, both tests must clear the threshold for a claim. This requires valid source tests. It does not require independence between tests.

Bonferroni over all 40 original targets leaves only RGMA below 0.05. Over just the five measured names, RGMA, MSTN and EDA2R have respective bounds of 0.00229, 0.0268 and 0.0469. The latter two results depend on the narrower family. The five-name comparison was developed **after** seeing the Swedish results. These sensitivities do not replace the authors' whole-panel result or correct for every analytic choice. No inference about a corrected SBMA time trend follows from the ALS P values.

### What else is known about Swedish RGMA?

- **Plasma and CSF.** After quality control, the baseline comparisons included 176 ALS cases and 123 controls for plasma, 165 cases and 14 controls for CSF. The plasma case estimate was −1.13 control standard deviations (95% CI −1.40 to −0.86, adjusted P = 2.61×10⁻¹⁴). For CSF it was −0.25 (−0.82 to 0.32, adjusted P = 0.732). Longitudinal samples were available for 72 cases in plasma and 39 in CSF. CSF showed no clear time trend (adjusted P = 0.866). The much smaller longitudinal subsets may select for survival and availability.
- **Functional assessments.** Higher baseline plasma RGMA was associated with more favorable repeated scores for dressing and hygiene, turning in bed, walking, orthopnea and respiratory insufficiency. The corresponding adjusted P values were 0.00832, 0.0408, 0.0147, 0.0112 and 0.0276. Seven other items including all bulbar items and all 12 CSF associations missed 0.05. These are adjusted within the authors' analysis. The exact correction across domains is unclear. The authors interpret these as slower decline. Their supplementary methods describe a cubic spline for time and random intercept but do not specify a time-by-protein interaction. Obtain the formula before treating the coefficients as differences in decline rates.
- **Other outcomes.** The plasma mortality hazard ratio was 0.98 per standard deviation (95% CI 0.84 to 1.15, adjusted P = 0.948). In the same article's separate UK Biobank analysis, baseline RGMA had weak evidence for subsequent ALS or motor neuron disease status (P = 0.148, adjusted P = 1.00). Severity, prediction and diagnosis are different questions.
- **Detection.** The study used Olink Target 96 Neurology RGMA assay OID00305. The published plasma violin plot is far above the marked detection limit. This suggests an assay to benchmark in the same SBMA specimens. It does not give exact above-limit counts by group or prove better performance. The Swedish study retained below-limit values. The [SBMA discovery work](../assay/README.md) used Olink Explore 3072.

### Prior evidence and cohort overlap

The Global Neurodegeneration Proteomics Consortium (GNPC) already identified lower RGMA and ART3 in ALS. Its supplementary table reports a standardized RGMA coefficient −0.352 (adjusted P = 1.69×10⁻⁷) and both ART3 coefficients near −0.50 (adjusted P < 1.4×10⁻¹⁶). The three reagent IDs and UniProt labels match Dergai. GNPC's narrative reports 254 ALS cases. The coded counts in its Supplemental Table 4 did not reconcile directly to that analysis, and the Methods describe pooled controls for one ALS cohort. Count this as corroboration, with participant independence unresolved. It is a case comparison, with no additional functional test here.

Dergai's US cohorts and Swedish ALSrisc have distinct reported study sources. The 2026 Ran et al. Olink HT phenoconversion study shares the Miami CRiALS and PGB1 parent studies with Dergai. Several studies also reuse UK Biobank. Do not add those sample totals as independent replications. A November 2026 Answer ALS preprint abstract places ART3 among three leading progression markers and reports validation of the set in Target ALS. The abstract does not establish individual ART3 replication or an RGMA result. Full-text requests returned HTTP 429. No preprint outcomes enter the calculations above.

**Current impact 5/10, potential 7/10.** High confidence in table extraction and moderate confidence in cross-study interpretation. The main alternative explanations are disease severity, loss of muscle mass, survivor selection, and assay sensitivity. A biomarker team can now justify a specific disease-control and assay comparison. To advance to a monitoring endpoint, require a reproducible within-person SBMA slope, aligned function or imaging, known analytical precision and added information beyond conventional markers.

## P23 · The signal within SBMA is weaker, and CSF is a separate question

**First observation 02:40:41, verified 02:43:27.** Supplemental Figure 6 in Tebbenkamp et al. shows UCL changes in log₂ protein abundance centered at zero at baseline. Its caption distinguishes displayed Pearson R from an age-adjusted mixed model using log-transformed months. It requires both |R| > 0.3 and nominal P < 0.05.

| Protein | Displayed R | Displayed P |
|---|---:|---:|
| RGMA | −0.4 | 0.02 |
| MEGF10 | −0.4 | 0.03 |
| DMD | +0.1 | 0.04 |
| ART3 | −0.1 | 0.81 |
| MSTN | −0.1 | 0.92 |
| EDA2R | +0.1 | 0.83 |

Only RGMA and MEGF10 pass the stated dual criterion. DMD has nominal P < 0.05 but misses the R requirement. The minimum Benjamini–Hochberg adjusted P over the 40 printed P values is 0.533, or 0.467 moving every value to its most favorable rounding limit. A stricter across-panel criterion thus finds no longitudinal hit here.

Of 40 displayed R values, 34 are negative, but only three of the original case–control differences were negative. Nine trends agree with the direction of the UCL case–control shift and 31 oppose it. Many markers and observations are correlated, so independent coin flips would be a poor null model. Shared preanalytical drift, visit composition, selection, baseline anchoring and changing amounts of muscle available to release proteins are alternatives. The small selected study does not establish that the entire signature worsens steadily.

**A compartment check.** Shimizu et al. reported higher CSF RGMA by ELISA in 30 Japanese patients with ALS compared with 24 patients with non-neurodegenerative disorders and 40 with other neurodegenerative disorders. Their figure also reports higher levels of a soluble form retaining the C-terminal domain in a subset of four per group. These are small, different comparison groups. Dergai and ALSrisc give weak CSF evidence by other technologies. No verified epitope map here establishes that the blood assays measure that same molecular form. Neither an increase nor a decrease in central signaling can be inferred from lower circulating immunoreactivity.

**Current impact 4/10.** High confidence in the figure audit. Mechanistic inference remains low-confidence. A useful follow-up is to measure circulating RGMA with assays recognizing defined molecular forms, compare concentrations against muscle imaging and activity, and assess within-person change separately from between-person differences. Confirmation in existing paired blood and CSF collections could help distinguish source and assay explanations.

## Inspected sources and replay

- [Pan et al., European Journal of Neurology, 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13545642/), Methods on ALSrisc and UK Biobank, Figure 3 and paired results. [Workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13545642.1/ENE-33-e70741-s003.xlsx), ST1 row 296, ST3, ST5 row 7, ST6 row 195, ST7 row 1177, ST8 row 315, ST10 row 282, ST11 row 242, ST12 row 4 and ST13 row 243. [Methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC13545642.1/ENE-33-e70741-s002.docx) on follow-up models. [Assay figures](https://pmc-oa-opendata.s3.amazonaws.com/PMC13545642.1/ENE-33-e70741-s001.pptx), slide 5 panel D, eighth row, first column.
- [Dergai et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12894501/), [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12894501.1/ANA-99-393-s001.zip), S2 columns J:K rows 51, 66, 81, 262, 689, 1452, 2105. The codebook and Figure S5 disagree on time units. [Ran et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13577924/), Methods on parent cohorts. [Answer ALS preprint](https://doi.org/10.64898/2026.11.15.26368153), abstract only, checked through [Europe PMC](https://europepmc.org/article/PPR/PPR1373566) and Crossref.
- [GNPC, Nature Medicine, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12353841/), Figure 1d and Vignette 1 Methods. [Supplemental workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12353841.1/41591_2025_3834_MOESM3_ESM.xlsx), SuppTbl4 and aggregate SuppTbl5 A:G, BT:BW, rows 277, 5567 and 6409. Only aggregate comparisons enter this analysis.
- [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), p. 8 and [Supplemental Figure 6](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf), p. 6. The 40 plotted aggregate R and P labels were transcribed in row order. [UniProt Q96A32](https://www.uniprot.org/uniprotkb/Q96A32/entry) identifies MYL11 as the current name for MYLPF. Source [workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) Fig4 A:B and Fig2 B.D+Fig3 A:C.
- [Shimizu et al., Science Advances, 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10665002/), Figures 1A and 2A–D and Methods describing the human CSF ELISA.

Use Python 3.12 with pandas 2.2.3, numpy 2.3.5, scipy 1.17.0 and openpyxl 3.1.5. Keep the sibling folder `als_progression`. Download the original workbooks and ZIP separately. The optional last argument reads the GNPC aggregate sheet solely to reproduce the case-status comparison.

    python analyze.py /path/to/jci.insight.176383.sdval.xlsx /path/to/ANA-99-393-s001.zip /path/to/ENE-33-e70741-s003.xlsx /path/to/new-results [/path/to/41591_2025_3834_MOESM3_ESM.xlsx]

Compare [ALS time analysis](results/als_time_comparison.csv), [reagent-specific coefficients](results/als_time_reagents.csv), [Swedish outcomes](results/sweden_focal.csv), [all 24 Swedish plasma and CSF domain results](results/sweden_rgma_domains.csv), [GNPC cases](results/gnpc_cases.csv) and [SBMA follow-up](results/sbma_followup.csv). No participant-level analysis or re-identification was performed.
