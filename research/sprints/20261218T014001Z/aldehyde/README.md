# P57 · A large ALS protein change with an uncertain source

AI-assisted and exploratory · 18 December 2026 UTC · [Earlier comparison](../als_effects/) · [How it emerged](../als_validation/overlap/transfer.md) · [Stage and variance audit](stage.md)

**Keep ALDH3A1 as a challenge assay.** This protein looks unusually promising alongside neurofilament light (NEFL) in one ALS plasma dataset. Yet almost none of the measurements needed to argue for an SBMA comparison are secure. The two SBMA sites disagree in sign and detection. One aptamer-based study has a much smaller signal on its own scale. Tissue origin and medication effects are unresolved. Before expanding a clinical panel, run the same assay on matched SBMA, ALS and neurological control specimens with a second measurement method, reporting the fraction above detection by group and site.

## P57a · A large case shift survives within-source comparisons

**15:13 forecast, 15:14 and 15:26 results.** We expected a substantial contribution from sample source, medication or censoring. We already knew the published effects from [P18](../als_effects/). The two Olink cohorts in [Chia et al. Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12532604/) give +2.22 and +2.64 NPX for discovery and replication plasma. Here is a different analysis of their public matrix using age, sex and plate where variable. ALS–control differences are positive on all nine plates separately (+1.64 to +2.93).

| Plasma set | ALS / controls | Difference, NPX | Conventional SE | HC3 SE | Residual variance ratio |
|---|---:|---:|---:|---:|---:|
| All, including Extra | 245 / 415 | 2.292 | .121 | .144 | 5.87 |
| Heparin | 207 / 164 | 2.320 | .162 | .150 | 5.12 |
| EDTA | 38 / 251 | 2.364 | .187 | .351 | 7.43 |
| EDTA vs neurological controls | 38 / 186 | 2.397 | .200 | .353 | 8.06 |
| Men | 133 / 232 | 2.019 | .157 | .190 | 4.97 |

The rows overlap. The larger residual variance in cases matters most when there are few cases. Across sources, 234/245 ALS and 385/415 control measurements exceed the recorded detection limits. Clinical data do not permit ruling out medication, sampling context, disease duration or other correlated differences. The results weigh against simple between-plate confounding or censoring as the sole explanation.

In logistic regression alongside NEFL, age, sex and tube, adding ALDH3A1 increased Testing AUC from .9592 to .9845, a paired difference of .0253 (SE .0126). Replacing lower values by the detection limit gave .9845. Adding detection status alone gave .9606. For Extra the gain was .0290 (SE .0227), for EDTA neurological controls .0449 (.0259) and in men .0108 (.0093). All analyses follow a large exploratory search. These gains hold training fixed and omit selection costs. Extra is small and uses related normalization. The earlier [source check](../als_validation/collection/) applies.

**Why this cannot be transferred directly to SBMA.** In [Tebbenkamp et al. Fig2 B.D+Fig3](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), row 1644 NIH gives +.451 (P=.077) with 96.7% above detection. Row 2069 UCL gives −.477 (P=.134) with **0% above detection**. A small coefficient at a floor need not represent a low underlying amount. Request the two plate reports, thresholds, assay versions and specimen details. Current impact 5/10 for comparator design, high confidence on arithmetic and low on transport. Potential 7/10 with reproducible incremental sensitivity at fixed specificity in new symptomatic referrals, including SBMA.

## P57g · Check another platform, fluid and physiological context

**Forecast 15:24, results 15:25–26.** Predicted larger blood than CSF evidence. The following workbooks were inspected directly. Assay scales and cohort composition differ.

- [Dergai et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12894501/), [supplementary ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC12894501.1/ANA-99-393-s001.zip), Table S2 row 269, seq.11480.1, P30838. Plasma log₂ intensity +.14 and +.17 in the two cohorts (adjusted P=.0088 and .069). Discovery first-visit limma +.10, adjusted P=.097. No clear functional association (adjusted P=.94 and .76) or CSF association (−.0118 and −.0203, adjusted P=.82 and .71). Chia’s other CSF sample in Table 1 also gives a small negative estimate, −.04, P=.057.
- [GNPC](https://pmc.ncbi.nlm.nih.gov/articles/PMC12353841/), [SuppTbl5 row 511](https://pmc-oa-opendata.s3.amazonaws.com/PMC12353841.1/41591_2025_3834_MOESM3_ESM.xlsx), same reagent identifier 11480-1. Standardized ALS effect +.139, raw P=.0171, adjusted P=.423. Also a positive Alzheimer’s disease association, +.0651, adjusted P=5.35×10⁻⁸. Population and ascertainment differences remain. See [cohort overlap cautions](../als_comparison/).
- [Pan et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13545642/), [ST2 row 772 and ST7 row 1884](https://pmc-oa-opendata.s3.amazonaws.com/PMC13545642.1/ENE-33-e70741-s003.xlsx). No measurement in the Swedish study. The UK Biobank risk analysis lists +.07 (−.03 to .18). That resource overlaps with Su et al., [stage audit](stage.md).

**Where is the blood signal coming from?** In Chia ALS cases, removing age, sex and plate trends gave partial correlations .09 with NEFL, .06 with titin and .14 with CA3. Among 2,861 other uniquely named assays, the top absolute linear correlations were SHBG (.317), FGF21 (.301), PDCD1 (.301), PRSS2 (.289) and CPA1 (.283). Ranking each protein before adjustment gave PDCD1, SHBG, CPA1, HMOX1 and CELA2A. In controls KRT18 led the linear ranking (.333). Several pancreatic, metabolic and epithelial markers justify checking other sources of circulating ALDH3A1. The list was chosen by observed rank and may reflect collection conditions or common disease effects. It cannot localize expression.

**Current impact 5/10.** Moderate support for a blood-specific research question, low for a particular organ. Paired methods in the same samples and timed treatment histories are a higher priority than extrapolating the concentrations between studies.

[Plasma code](plasma.py) · [Execution and limitations](stage.md)

[Human biopsy evidence, P57e](human.md) · [Assay and inventory checks](human-method.md)

[Mouse tissue neighborhoods and conflicting injury readouts, P57h](spatial.md)

[UBR4 study, RNA column alignment and what Fig 5A actually shows, P57k.1](ubr4/)

[What persists after treatment, P57b/i/j and P59](mouse.md) · [Muscle size and RNA, P57k.2–3](ubr4/transfer.md)
