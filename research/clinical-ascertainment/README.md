# Clinical ascertainment in SBMA: equal prevalence can conceal discordant classification

**SBMA Open Research — independent aggregate-data research note | 1 December 2026**

**Evidence IDs:** DE-08 (imaging endpoint agreement and laboratory-based cohort ascertainment); DE-09 (composite lipid phenotype versus coded comorbidity).  
**Evidence level:** secondary descriptive reconstruction from published aggregate human observational data; exploratory, not peer reviewed.  
**Scope:** spinal and bulbar muscular atrophy (SBMA; Kennedy disease). No treatment or testing recommendation, no patient-specific information, no new clinical data.

## Plain-language overview

The same published SBMA study found signs of liver fat in 79% of participants by each of two imaging tests. That sounds as though the tests identified the same people, but the published counts imply that four of fourteen people received different classifications depending on which imaging measurement was used. At least three of the four people who did not have elevated ALT (a blood marker often interpreted in the context of liver evaluation) nevertheless had imaging evidence of fat accumulation. This is useful for researchers designing consistent cohort definitions, not evidence that a particular test should be used clinically.

A separate Italian study reported individual lipid abnormalities in only about 40–68% of its participants, whereas a Korean administrative study reported lipid-disorder coding in 88.4%. Counting overlapping abnormalities correctly reveals that 90.4% of the Italian cohort had at least one of just two measured lipid abnormalities. Thus, the seemingly discrepant percentages need not imply a real geographic biological difference. The measurement definitions are not identical, and the studies cannot establish comparable population frequencies.

## Methods

We selected two specific ascertainment questions after inspecting the existing research notebook and v0.1.0 diagnostic epidemiology dossier. The source counts were known or retrievable; the paired imaging classification, exact dual lipid union and related identification bounds are new aggregate arithmetic in this note, not newly observed participant outcomes. We extracted numeric counts from original publications and an original conference abstract, transcribed them into `inputs.csv`, and generated `results.csv` with `python3 reproduce.py` (Python standard library only). This is a bounded targeted analysis, not a systematic review or pooled prevalence analysis.

For two sets of sizes A and B among N people, the intersection is A + B − union when the union is reported. Otherwise the intersection is bounded by max(0, A + B − N) and min(A, B). These are logical bounds, not statistical confidence intervals. No individual-level dataset, identities, or linkage was reconstructed.

## DE-08 — paired imaging results hide individual-level disagreement

**Status: KEEP — exact descriptive aggregate reconstruction, conditional on published counts; clinical generalizability unverified.**

Sources: [Guber 2017](https://doi.org/10.1212/WNL.0000000000004748), [Francini-Pesenti 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6390113/), [full Acta Myologica issue](https://old.actamyologica.it/wp-content/uploads/2019/01/Riv_Acta_myol_3_2018.pdf#page=17)

Guber et al. (2017) studied hepatic steatosis in two NIH research cohorts. The separate group B contained 14 genetically confirmed males with SBMA and 14 age-matched male controls. The source defined the combined imaging phenotype as a positive finding by either ultrasound or magnetic resonance spectroscopy (MRS). Within group B the authors report 11/14 positive on ultrasound, 11/14 positive by liver-dome MRS, and 13/14 positive on either. MRS was blinded in group B. [1, Methods pp. 2481–2482; Results p. 2483; Table 2 p. 2484]

### Exact paired classification derived from the three aggregate margins

| | MRS positive | MRS negative | Total |
|---|---:|---:|---:|
| Ultrasound positive | 9 | 2 | 11 |
| Ultrasound negative | 2 | 1 | 3 |
| Total | 11 | 3 | 14 |

The intersection is 11 + 11 − 13 = **9 participants**. Each modality classified 2 other participants positive whom the other classified negative. Consequently:

- Marginal positivity was identical: 11/14 (78.6%) for each.
- Discordance was 4/14 (**28.6%**).
- Observed agreement was 10/14 (71.4%); chance-expected agreement from the margins was 130/196 (66.3%), giving descriptive Cohen's κ = **0.152**.
- The either-positive endpoint counted 13/14 (92.9%), not 11/14.

This is an aggregate cross-tabulation implied uniquely by the reported values, contingent on both modalities being assessed in the same 14 participants as the source describes. No sensitivity/specificity, diagnostic superiority, causal interpretation, or inference to population-level test accuracy follows: neither assay is designated an independent reference standard, the sample is small, and κ depends on event prevalence.

### Consequence for research-cohort filters

The same source reports 10/14 with ALT above its stated upper threshold, leaving 4/14 without elevated ALT. Without joint ALT–imaging counts, at least max(0, 13 + 4 − 14) = **3 and at most 4** of those four participants had at least one positive imaging result. For MRS alone the analogous bound is 1–4 of those four. A research data filter excluding non-elevated ALT participants could omit imaging-positive participants in this study; the exact individual overlap, screening accuracy, and clinical implications are unknown.

The source additionally reported positive ultrasound and MRS in 2/14 male controls each, but the published summary does not establish overlap. The control either-positive count is therefore 2–4/14 on available margins and the corresponding crude, non-adjusted sample prevalence ratio is bounded at 3.25–6.50. This is an identification interval for a derived sample ratio, not an uncertainty interval, and does not adjust for demographic differences. Do not combine it with the single-modality ratio or report a single estimate for the combined endpoint.

### Independent corroborating limitation: imaging coverage and severity grading

Francini-Pesenti et al. (2018) report 22/24 ultrasound-positive SBMA participants selected from a 47-person Italian clinical cohort. Their methods describe selecting the 24 randomly. Observed ultrasound positivity was 91.7%; 23 participants were not imaged. The true classification fraction within the **47 enrolled people** under the same test is logically bounded by 22/47 (46.8%) and 45/47 (95.7%), assuming the untested results could be anywhere between all negative and all positive. These extreme bounds describe missing outcome information, not a plausible epidemiologic range; random selection, if implemented effectively, allows the sampled fraction to estimate the cohort fraction. A conventional binomial Wilson 95% interval for the imaged subset is 74.2–97.7% (not finite-population-adjusted and not a population estimate). [2, Methods p. 205; Results p. 206]

New source consistency check: the Results prose describes 11 grade-I, 7 grade-II, 4 grade-III and hence 2 negative results among 24. This implies 13 grade 0/I and 11 grade II/III. Table 2 instead gives 12 and 12 for these same grouped thresholds. The prose and table cannot both be exact counts for the same classifications. The 22/24 headline has been retained as published; severity-stratified counts and the associated subgroup mean differences cannot be independently reconciled and should remain explicitly unresolved. [2, Results p. 206, Table 2 p. 208]

### Research implication and falsification criterion

For future observational studies, report modality-specific denominators, the paired modality classification table, laboratory eligibility and missingness, a consistent prespecified definition of hepatic phenotype, and whether an independent reference standard/reader adjudication was used. A replication in a larger, systematically evaluated cohort that shows strong paired agreement and materially fewer discordant classifications would weaken the generality of this finding; it would not alter the arithmetic of the historical 14-person study. The ALT bounds would narrow if joint aggregate counts were made available. A corrected grading cross-tabulation from the 2018 study could resolve its table/prose discrepancy.

## DE-09 — an exact dual-lipid union exposes phenotype-definition mismatch

**Status: KEEP — exact descriptive aggregate reconstruction; cross-cohort comparability explicitly NOT ESTABLISHED.**

Sources: [Querin 2016](https://doi.org/10.1136/jnnp-2015-311305), [Park 2023 EAN EPO-404](https://www.ean.org/fileadmin/user_upload/ean/congress-2023/EAN2023AbstractBook.pdf#page=587), [Park 2023 journal abstract](https://pubmed.ncbi.nlm.nih.gov/37389590/)

Querin et al. (2016) report biochemical measures in 73 Italian clinical SBMA participants. Among them, 40/73 had high total cholesterol, 50/73 had low HDL cholesterol, and the Results prose specifies 24 of the low-HDL participants also had elevated total cholesterol. The study also reports 29/73 above its LDL reference and 35/73 above its triglyceride reference; seven participants took lipid-lowering medication. [3, Results and Table 1, p. 812]

The exact two-measure aggregate table is:

| | Low HDL | Not low HDL | Total |
|---|---:|---:|---:|
| High total cholesterol | 24 | 16 | 40 |
| Not high total cholesterol | 26 | 7 | 33 |
| Total | 50 | 23 | 73 |

Thus, the count with high total cholesterol **or** low HDL is 40 + 50 − 24 = **66/73 (90.4%)**, even though the two individual marker frequencies are 54.8% and 68.5%. Without cross-tabs for LDL and triglycerides, the count with any of the four abnormalities is bounded by 66–73, i.e. 90.4–100%. That broad composite is not a validated diagnosis or a treatment threshold and uses the article's own laboratory reference limits.

By contrast, Park et al.'s 2023 Korean nationwide administrative analysis reports hyperlipidemia coding in 88.4% of health-insurance records, with a 2016–2019 observation window. The original EAN 2023 conference abstract states 294 persons with an SBMA code and 88.4% with the E78 code group. Conditional on the conference denominator applying to that percentage and conventional rounding to one decimal place, there is exactly one compatible integer count, 260/294 = 88.435%. The journal abstract reports the same 88.4% value; the article full text was not independently accessed in this review. The conference and journal outputs appear to be related (same timeframe, code and percentage); they are not independent replications. [4, EPO-404, printed p. 580; 5, abstract]

### Interpretation

This **removes one misleading comparison**, not the requirement for a properly matched one. The Italian 90.4% and Korean 88.4% are derived/administrative sample summaries respectively; they do not establish equivalent phenotypes, cross-country prevalence, a causal effect of SBMA on lipids, or a general population-relative risk. The Italian measurements are cross-sectional laboratory values in a clinical referral cohort under that study's thresholds; the Korean quantity is diagnosis coding over a multi-year claims window and can reflect treatment, accumulated encounters and coding practices. The cohorts differ in time, health system, sampling, medication, and potentially age and other characteristics.

A defensible comparative study would use shared thresholds, medication status, numerator and denominator, age and healthcare-contact structure, and prespecify whether the endpoint is laboratory abnormality, clinician-verified diagnosis, or administrative diagnosis. Publish intersections for the individual components alongside the overall composite. Persistence of a material difference after those standardizations would weaken the measurement-only explanation; it remains untested here.

## Limits and relevance

- This note adds exact aggregate set reconstructions, logical bounds and one source-consistency flag to earlier source-count audits. It adds no new patient outcomes, no diagnostic validation and no evidence of intervention efficacy.
- Hepatic imaging classification and lipid coding are different research questions; no pooled estimate is attempted.
- Both Italian studies may share participants or referral networks (shared author and Padua affiliation), so do not count them as independent cohorts; overlap is unverified.
- Guber group A explicitly includes participants from earlier NIH clinical/exercise protocols (NCT01369901, NCT00004568); group B is a separate study (NCT02124057). We used only group B for the new paired reconstruction and did not aggregate enrollment.
- An original article count/threshold may contain reporting errors. The calculations are conditional on those published counts; source discrepancy is preserved.
- These methods support data harmonization and improve interpretability of clinical observational studies. They are not clinical advice.

## Reproduction

Run `python3 reproduce.py` in this directory. It reads `inputs.csv` and regenerates `results.csv` deterministically. It uses only Python 3's standard library. Every input links to a source locator; no external downloads or individual records are required. 

## Primary sources and retrieval depth

1. Guber RD et al. *Nonalcoholic fatty liver disease in spinal and bulbar muscular atrophy.* Neurology. 2017;89:2481–2490. DOI [10.1212/WNL.0000000000004748](https://doi.org/10.1212/WNL.0000000000004748); [PubMed 29142082](https://pubmed.ncbi.nlm.nih.gov/29142082/). Full original PDF accessed: [Neurology](https://n.neurology.org/content/neurology/89/24/2481.full.pdf). Methods on pp. 2481–2482; prevalence of fatty liver Results on p. 2483; Group B Table 2 and comparison with male controls on p. 2484.
2. Francini-Pesenti F et al. *Prevalence of metabolic syndrome and non-alcoholic fatty liver disease in a cohort of Italian patients with spinal-bulbar muscular atrophy.* Acta Myol. 2018;37:204–209. [PMC6390113](https://pmc.ncbi.nlm.nih.gov/articles/PMC6390113/); [publisher issue PDF](https://old.actamyologica.it/wp-content/uploads/2019/01/Riv_Acta_myol_3_2018.pdf#page=17). Full original article accessed in issue PDF: Methods p. 205, Results p. 206, Table 2 p. 208.
3. Querin G et al. *Non-neural phenotype of spinal and bulbar muscular atrophy: results from a large cohort of Italian patients.* J Neurol Neurosurg Psychiatry. 2016;87:810–816. DOI [10.1136/jnnp-2015-311305](https://doi.org/10.1136/jnnp-2015-311305). Full [original PDF](https://jnnp.bmj.com/content/jnnp/87/8/810.full.pdf) accessed, p. 812 Table 1 and Results prose.
4. Park J, Park J. *Epidemiology and comorbid disease of Spinal and bulbar muscular atrophy in South Korea.* EAN 2023 Abstract Book, EPO-404, printed p. 580 (PDF page 587). [Original abstract book](https://www.ean.org/fileadmin/user_upload/ean/congress-2023/EAN2023AbstractBook.pdf#page=587). Full conference abstract accessed.
5. Park JM, Kang M, Park JS. *Incidence and prevalence of Spinal and bulbar muscular atrophy in South Korea: a nationwide population-based study.* J Neurol. 2023;270:5017–5022. DOI [10.1007/s00415-023-11842-8](https://doi.org/10.1007/s00415-023-11842-8); [PubMed 37389590](https://pubmed.ncbi.nlm.nih.gov/37389590/). Journal abstract accessed only.

Source retrieval and computation completed on 1 December 2026. AI-assisted targeted source reading and arithmetic; no claim of independent peer review.
