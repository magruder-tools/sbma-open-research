# Clinical treatment evidence and trial interpretation

SBMA Open Research · v0.1.0 · 30 November 2026

These are preliminary secondary analyses and research questions. Evidence labels are defined in the [index](../README.md). Sources are public; no individual-level clinical data are redistributed. Numerical source checks and computational agreement do not establish independent clinical or biological replication.

## TE-01 — The early-disease leuprorelin swallowing signal differs across studies
**Status: regulatory source comparison.**

The original JASMITT report showed a treatment-minus-placebo difference of −9.8 percentage points (95% CI −17.1 to −2.5; p=.009) in first-swallow barium residue among participants with disease duration below ten years. In JASMITT-11DB, among previously untreated participants with weakness onset below ten years (35 treatment, 33 placebo), the adjusted between-arm difference was −0.03 points (90% CI −4.06 to +3.99; p=.989). The later study's eligibility, baseline severity and analysis differed. This materially weakens confidence in duration alone for this particular imaging endpoint; it does not settle effects on choking, pneumonia or other clinical outcomes.

Sources: [Katsuno et al., Lancet Neurology 2010](https://doi.org/10.1016/S1474-4422(10)70182-4); [PMDA study summary, printed p. 66](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf). Full extraction: [comparison CSV](../clinical-evidence/leuprorelin_source_comparison.csv).

## TE-02 — The original early-versus-late interaction remains uncertain
**Status: exploratory aggregate reconstruction.**

Among participants with the original swallowing measure, the reconstructed early-minus-later duration treatment contrast was approximately −7.35 points (nominal 95% CI −18.76 to +4.06, p=.205), under an unadjusted common-variance reconstruction from rounded summaries. More precise regulatory inputs yielded a similar estimate (−7.42, p=.200). The interaction is uncertain despite the favorable result within the early subgroup.

Sources: [original trial](https://doi.org/10.1016/S1474-4422(10)70182-4); [Japanese clinical review](https://www.jstage.jst.go.jp/article/clinicalneurol/52/11/52_1207/_pdf); [PMDA review](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf).

## TE-03 — Long-term leuprorelin follow-up reuses trial participants
**Status: regulatory source audit.**

For a long-term observational comparison of 36 treated and 29 untreated participants, regulator footnotes describe 32 of 36 treated participants as continuing one earlier trial and four as coming from another earlier open study. The untreated group was selected from a 44-person natural-history study. The applicant dossier reports 84-month functional observations for 27/36 treated and 9/29 untreated participants. A composite pneumonia-hospitalization/death outcome had p=.021, while death alone had p=.248. Participant reuse and differential follow-up restrict interpretation; this source does not establish a mortality benefit or an independent randomized replication.

Sources: [PMDA A100, printed p. 17, footnotes 12–13](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf); [applicant dossier K101, pp. 71–74](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K101_1.pdf).

## TE-04 — AJ201 presentation uses responder-share percentages
**Status: descriptive figure reconstruction; denominator unresolved.**

An April 2026 sponsor deck gives 17 active and eight placebo participants on slide 14. The following slide explicitly displays 23 people; the plotted segments imply 17 active and six placebo. On the six-minute walk, 11/17 active and 4/6 plotted placebo participants were stable or improved (64.7%, 66.7%). The highlighted 73% corresponds to 11/15 responders assigned active treatment. The two missing placebo observations, precise thresholds and analysis population require clarification. For the other plotted outcomes, the same denominator issue applies. This is descriptive sponsor-chart interpretation without patient-level outcomes or confirmatory inference.

Source: [AnnJi April 8, 2026 investor presentation](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf), slides 14–15.

## TE-05 — AJ201 margins do not show whether the same individuals improved
**Status: mathematical bounds under stated assumption.**

The plotted stable-or-improved counts on walking, SBMAFRS and physical-function quality of life were 11, 10, 13 of 17 active participants and 4, 1, 2 of six placebo participants. If the outcome columns refer to the same individuals, between zero and ten active participants could have met all three, and between zero and one placebo participant. A joint outcome table and complete endpoint denominators are needed. Stability and improvement were combined by the sponsor.

Source: [same presentation](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf), slide 15. Pure arithmetic bounds.

## TE-06 — Exercise subgroup differences merit a direct interaction estimate
**Status: exploratory figure-based aggregate calculation.**

In the randomized exercise versus stretching study, the prespecified total AMAT endpoint was inconclusive. A reconstruction of the functional-subscale change bars yielded estimated treatment contrasts +1.69 points in the lower-function group and +0.03 in the higher-function group. The direct contrast was +1.66 (nominal 95% CI −0.30 to +3.63, p=.095). An effect by baseline severity is plausible but remains uncertain; ceiling effects and completer analysis matter.

Source: [Shrader et al.](https://doi.org/10.1002/acn3.208), Figure 2 and subgroup supplement.

## TE-07 — The dutasteride fall signal is sensitive to the statistical test
**Status: aggregate calculation.**

Nine of 25 treated and 16 of 25 placebo participants reported a fall. Risk ratio 0.56 (approximate 95% CI 0.31–1.02); Pearson p=.048, two-sided Fisher p=.089. The small sample and secondary safety endpoint leave uncertainty. The primary muscle-strength estimate also had an interval spanning zero.

Source: [Fernández-Rhodes et al.](https://doi.org/10.1016/S1474-4422(10)70321-5), adverse-event table.

## TE-08 — Serious-fall reporting differs between publication and trial registry
**Status: unresolved source discrepancy.**

The registry lists two people per arm with falls requiring hospitalization. Publication supplemental serious-event narratives explicitly identify two fall-related events on placebo and do not describe corresponding events among the four dutasteride narratives. Different reporting windows or coding rules could explain this. Seek aggregate reconciliation before estimating serious fall rates.

Sources: [trial supplement](https://ars.els-cdn.com/content/image/1-s2.0-S1474442210703215-mmc1.pdf); [NCT00303446 results](https://clinicaltrials.gov/study/NCT00303446?tab=results).

## TE-09 — A pooled Japanese academic follow-up report provides uncertain long-term results
**Status: regulatory/academic source recovery.**

A KAKEN final report (18K07523) describes 392 pooled records including previous trials and observational data. The pooled total is not an additional independent cohort; displayed analysis boxes total 377, and exact denominators require clarification. The reported ALSFRS-R annual slopes were −0.402 versus −0.490 points (p=.6198). A selected 47-person group with two years of records either side had slopes −0.528 and −0.292 (p=.3185). Observational selection, repeated cohorts and missingness constrain interpretation.

Source: [KAKEN 18K07523 final report](https://kaken.nii.ac.jp/file/KAKENHI-PROJECT-18K07523/18K07523seika.pdf), summary, Table 2 and Figure 1.

## TE-10 — The CRECKET clinical outcome report remains a discoverability gap
**Status: source-search result, unresolved.**

> [!IMPORTANT]
> **Review · 17 December 2026**
>
> Read “45-person enrollment” below as **a target of 45**. [UMIN000012503](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000014611) specifies the target sample size. The actual enrollment field in the Results section was blank when reviewed. The [protocol](https://pmc.ncbi.nlm.nih.gov/articles/PMC5859194/) describes the plan. We could not confirm actual enrollment, the analysis population or the primary treatment effect from those records.

The registered creatine study CRECKET had a stated 45-person enrollment and follow-up ending in 2015. Japanese conference abstracts document operations, and the public protocol is identifiable. The numerical primary clinical outcome and actual analysis population were not located in the targeted source review. A distinct 52-person observational biomarker study cannot substitute for it. Missing public results do not imply a negative or positive trial.

Sources: [UMIN000012503 registry](https://center6.umin.ac.jp/cgi-open-bin/ctr_e/ctr_view.cgi?recptno=R000014611), [2016 Japanese conference supplement MSP-18-3/4](https://neurology-jp.org/Journal/public_pdf/56_supplement_03.pdf).

## Further interpretation notes · 17 December 2026

- **TE-04 and TE-05.** The [sponsor’s walking chart](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf#page=15) suggests 11 of 15 apparent responders received active treatment. The within-arm readings are 11/17 and 4/6. The relation of six plotted placebo observations to the eight on the previous slide remains unclear. Here “missing” means unaccounted for in this chart comparison. [Sensitivity check](../review-notes.md#what-the-numbers-can-support)
- **TE-08 and TE-09.** Reconcile serious-event definitions and reporting windows before comparing counts. Treat pooled records as potentially overlapping. [TE-08](../review-notes.md#te-08) · [TE-09](../review-notes.md#te-09)
- **TE-11.** The [adjusted treatment-by-time estimand](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=54) and the [unadjusted last-visit reconstruction](../pioneer-endpoint-audit/README.md) answer different questions. The latter cannot establish equivalence or replace the trial analysis.
