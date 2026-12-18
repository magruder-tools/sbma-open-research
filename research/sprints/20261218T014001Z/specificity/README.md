# The most robust SBMA ranking markers also occur in ALS studies

AI-assisted exploratory cross-check. Times are UTC, 18 December 2026. Comparisons use published group summaries. The same genes can be measured by different reagents with different sensitivities.

## P15 · Why exercise history belongs in a validation study

**Forecast 02:07:37, first results 02:08:57, extended checks 04:04:33.** Of the 19 SBMA markers that survived the [P14 ranking and detection checks](../assay/README.md), HSPB6 was the only one with all readings reported above detection at both sites. That makes it useful for an analytical comparison. Independent evidence makes it difficult to interpret solely as a marker of SBMA.

- In ALS, plasma HSPB6 was higher in both [Dergai](../als_progression/README.md) comparisons. The assay with identifier seq.19127.1, UniProt O14558, row 16 of Table S2, has adjusted P values 6.9×10⁻²¹ and 0.000198 for disease status. ALS functional-score associations are weaker, with adjusted P 0.044 and 0.79. The same identifier also has a positive standardized association of 0.389 in the [consortium comparison](../als_comparison/results/gnpc_cases.csv), source row 2466.
- [Stemmerik et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12093346/), Table 2, body row 14, report maximum mean post-exercise HSPB6 increases of **1.74-fold** in Becker muscular dystrophy and **1.95-fold** in limb-girdle muscular dystrophy R9, with the same UniProt accession. The Copenhagen protocol included nine and eight participants in those groups and measured plasma by SomaScan 7K at rest and 0, 2, 4 and 24 hours after exercise. The table takes the largest excursion in each group. It selects proteins using abundance and exercise criteria, including a 1.25-fold threshold. The response time and direction in SBMA remain unknown.
- Twelve exact gene labels from the 40 are present in this 26-row exercise list, including eight of the 19. No same-person comparison was attempted. The study identifies activity as a plausible source of variability to measure. It cannot explain the size of a case–control difference in a different assay, condition or sample.

**Current impact 4/10.** High confidence in the reported comparisons. Limited confidence in extrapolation to SBMA. Record recent physical activity, use a standardized pre-assessment collection time and collect blood before exertional testing when evaluating circulating muscle proteins.

## P17 · Disease and presymptomatic lists

**Forecast 02:24:32, outcome 04:04:33.** The forecast was that at least half the panel would match a selected ALS list and that the disease-state signs would usually agree. Prior work had already identified widespread sign agreement in Chia. The new question here includes two additional screening strategies and tests the subset selected for its tolerance of unfavorable SBMA ranking and detection assumptions.

| Check | All 40 | P14 group of 19 | Other 21 |
|---|---:|---:|---:|
| Chia 33 large discovery hits | 22 | 16 | 6 |
| Both Chia adjusted P < 0.05 | 11 | 8 | 3 |
| Dergai replicated plasma case status, same direction as SBMA | 16 | 13 | 3 |
| Ran 137 clinical ALS hits, same direction as SBMA | 31 | 16 | 15 |
| Ran 92 with primary modeled presymptomatic change | 29 | 16 | 13 |
| All three Ran timing analyses | 22 | 13 | 9 |
| Forecast union of Chia 33, Dergai replicated and Ran 92 | **32** | **19** | **13** |
| Union of both Chia tests, Dergai replication or all three Ran timing tests | 29 | 17 | 12 |
| Intersection of the last three stricter requirements | 5 | 4 | 1 |

All 32 in the forecast union have at least one matching **disease-state** direction. The five in the stricter intersection are **CA3, CSRP3, HSPB6, MYBPC1 and MYBPC2**. That intersection is post hoc. Dergai had 31 exact gene matches to the SBMA set across 35 reagents. A gene qualified if any exact reagent passed both adjusted P thresholds in one direction. Of the 31 covered, 24 were in the forecast union. See [group counts](results/groups.csv), [full panel](results/panel.csv) and [selected SomaScan rows](results/Soma_focal.csv).

### How much does timing depend on the model?

[Ran et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13577924/) report earliest times before clinically manifest ALS when a fitted difference excludes zero. Values below are years relative to phenoconversion, with negative values denoting an estimated earlier shift. A dash means that this model did not identify significant presymptomatic change. These are population trajectory estimates. They are not individual onset dates or evidence of a timing effect in SBMA.

| Protein | S1 row, ALS log₂ change | S2 row | Primary | Converters only | Pre-conversion visits only |
|---|---:|---:|---:|---:|---:|
| HSPB6 | 18, +0.88 | 38 | −6.35 | −2.86 | −5.66 |
| EDA2R | 4, +1.40 | 29 | −8.18 | −7.39 | −7.52 |
| TTN | 45, +0.95 | 96 | −2.97 | −1.65 | −0.78 |
| ART3 | 14, −1.01 | 11 | −3.19 | −2.07 | — |
| RGMA | 33, −0.57 | 82 | −1.21 | — | — |
| PHOSPHO1 | 76, +0.31 | 75 | −7.15 | −7.27 | −7.27 |

The case–control model used 35 clinically manifest ALS cases and 59 controls, 126 visits per group, among 5,298 retained Olink Explore HT proteins. The primary timing analysis uses 68 people and 328 visits, combining 33 converters with the 35 clinical cases. The two sensitivity analyses use 202 and 140 visits in the same 33 converters. A two-stage generalized additive mixed model first estimates expected age- and sex-matched control trajectories, then differences relative to those expectations. The study uses Benjamini–Hochberg control in screening and smooth-term testing. Earliest change is based on a **pointwise** fitted 95% credible interval excluding zero, not a simultaneous confidence interval for the start of disease. A few S1 adjusted probabilities are stored as zero in the file. Treat these as limited numerical precision.

The lists differ in coverage and selection. A protein missing from a selected list cannot be called a negative result. PHOSPHO1, for example, met the narrow Chia small-effect criterion in one [P17 analysis](../als_effects/README.md). Ran found a positive estimate above log₂(1.2), while Dergai's two SomaScan disease estimates were −0.167 and +0.022. That aptamer has a reported plasma hemoglobin association of 0.52. The inconsistency challenges a general statement of negligible change.

Ran's Figure 5b describes similar temporal patterns in UK Biobank for seven proteins, including EDA2R, HSPB6, DTNB and CA3. UK Biobank generally supplied one sample and hospitalization timing was used as a proxy. Ran's discovery populations include Pre-fALS, CRiALS and CReATe PGB1. Dergai also uses CReATe material. Donor overlap is unresolved, so counts across papers cannot be added. The Chia splits share recruitment and processing. The consortium analysis and other ALS cohorts may overlap. No enrichment test assuming independent genes or cohorts was used.

**Current impact 4/10, potential 5/10.** High confidence in exact-name overlaps, moderate confidence in an actual shared biological signal and low confidence about transfer of timing estimates. Even the strongest SBMA assay rankings warrant disease and activity comparators. A side-by-side study should distinguish a common muscle or neuronal injury signal from additional disease-specific information.

## Sources and replay

- [Ran supplementary workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC13577924.1/41591_2026_4528_MOESM3_ESM.xlsx), Suppl Table S1 B4:I140 and Suppl Table S2 A6:D99, including notes below both. Main article Figure 1, Figure 2, Figure 5b, Methods Steps 1a and 2. All inspected directly.
- [Stemmerik article XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12093346.1/PMC12093346.1.xml), Methods, Figure 2, Table 2, identifier acn370035-tbl-0002. The title of its gene column says Entrez ID. Its entries are gene labels.
- [SBMA workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 A:B and Fig2 B.D+Fig3 A:C. [Dergai supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12894501.1/ANA-99-393-s001.zip), Table S2 in the internal 9-24-25 workbook. [Chia and P14 checks](../als_effects/README.md) supply the indicator columns in the sibling equivalence file.
- Use the original public inputs. Keep the sibling als_progression script and als_effects/results/equivalence.csv. Python 3.12, pandas 2.2.3, numpy 2.3.5, scipy 1.17.0 and openpyxl 3.1.5 were used.

    python analyze.py sbma.xlsx ANA-99-393-s001.zip 41591_2026_4528_MOESM3_ESM.xlsx PMC12093346.1.xml new-results
