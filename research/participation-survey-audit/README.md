# SBMA survey ascertainment and clinical-research participation denominators

SBMA Open Research · 1 December 2026

This is a secondary analysis of publicly reported aggregate survey counts and percentages. It does not estimate prevalence, infer individual genetic knowledge, or recommend clinical genetic testing. The published study is a valuable contribution to patient perspectives; the purpose here is to identify precisely which inferences its aggregate reporting supports.

## DE-11 — Respondent comparisons and participation planning need item-specific and invitation-frame denominators

**Status: Reproducible finite-frame bounds and exhaustive rounding-aware item-denominator audit; source definitions and population generalization unresolved.**

Yamada et al. (2026) examined genetic literacy and patient perspectives through a Japanese mailed survey and an international online survey. Their definition of high genetic literacy was an accurate response to a specified inheritance-risk question, not a universally validated general literacy score. The source recognizes potential nonresponse bias, different modes of survey administration, and differences in participants and care systems. We quantify these limitations using its Results, Figure 1, and Table 2. The earlier research notebook already identified the 628-versus-627 regional respondent discrepancy and a weighted-average difference in willingness. The new work uses exact invitation counts and exhaustive feasible item denominators, allowing arbitrary item nonresponse rather than requiring each subgroup's full tabulated denominator.

### 1. Invitation-frame bounds

The article's operational invitation denominator is 472 in Japan (498 mailed minus 26 unreachable); 298 gave valid responses. The international denominator is 923 invitations, with 330 valid responses after five exclusions for missing consent and one for residency in Japan. Table 2 reports high/other classification subgroup sizes of 112/185 in Japan, 63/130 in the Americas and Europe and 57/79 in Asia-Oceania. That gives 626 classified responses, two fewer than the 628 valid responses.

| Operational invitation frame | Invitation n | Valid responses | High / Other classified | Unknown classification | High among classified |
|---|---:|---:|---:|---:|---:|
| Japan | 472 | 298 | 112 / 185 | 175 | 37.71% |
| International | 923 | 330 | 120 / 209 | 594 | 36.47% |
| Combined invitation records | 1,395 | 628 | 232 / 394 | 769 | 37.06% |

The invitation-frame classification fraction is not identified. Conditional on treating every invitation record as having a well-defined binary result on the same question and making no assumptions about unknown results, let N be operational invitation records, H known high, O known other, and U=N-H-O. The arithmetic bounds are H/N and (N-O)/N, corresponding to every unknown record classified other or high respectively.

| Operational invitation frame | Lower bound | Upper bound |
|---|---:|---:|
| Japan | 23.73% | 60.81% |
| International | 13.00% | 77.36% |
| Combined | 16.63% | 71.76% |

The Japan-minus-international difference among classified respondents is +1.24 percentage points. The analogous operational-frame contrast can lie between **−53.63 and +47.80 percentage points**, absent restrictions on the two sets of unknown classifications. In a different illustrative scenario that imposes the same unknown-status high fraction q in both frames, the direction of this contrast switches at q≈39.33%. Neither the equality scenario nor either endpoint is an estimate of missing classifications.

These are deliberately assumption-light identification bounds, not confidence intervals or claims that the extremes are probable. Ineligible or duplicate invitation records and differing invitation modes can invalidate even the operational-frame estimand as a comparison of unique eligible people. The published denominator includes an international response later excluded for Japanese residency. We retain the source denominator to avoid pretending that the full invitation roster was independently verified. Generalization to all people with SBMA would require additional evidence on who was in the sampling frames, eligibility, participation, and survey measurement. Classifications of nonconsenting and nonresponding people are unobserved.

### 2. Can the Japan-only participation percentages be reconciled by unknown item response counts alone?

The Results text gives 96.3% for readiness to receive research information and 90.2% for interest in clinical research participation. The corresponding Table 2 subgroup entries are:

| Item | High subgroup (max n=112) | Other subgroup (max n=185) | Overall prose |
|---|---:|---:|---:|
| Receive research information | 100% | 92.5% | 96.3% |
| Participate in research | 92.9% | 82.8% | 90.2% |

The Japan sample has 298 valid responses, but the two classification subgroup sizes sum to 297. An audit should not assume every respondent answered every item. We therefore enumerate every pair of integer item denominators from 1 through the relevant subgroup maximum and every possible integer positive count whose fraction is within half a percentage unit of the last displayed digit of the printed percentage. Both rounding midpoint conventions are permitted. Integer pooling uses the sum of the subgroup positive counts and denominator counts, optionally including that one additional unclassified valid respondent as a positive answer, negative answer, or no answer.

Results:

| Item | Compatible high / other count-denominator pairs | All pooled combinations tested | Combinations compatible with printed overall percentage | Largest compatible pooled item denominator |
|---|---:|---:|---:|---:|
| Receive research information | 112 / 17 | 5,712 | 77 | 219 |
| Participate in research | 10 / 17 | 510 | **0** | Not identified |

For receiving research information, even the largest possible compatible pooled denominator is 219, so at least 79 of the 298 valid Japanese responses would have to be absent from that item's pooled denominator under these assumptions. For example, hypothetical subgroup counts of 112/112 and 99/107 yield 211/219≈96.347%, which rounds to 96.3%; these are compatibility witnesses, not recovered data.

For participation, **no tested integer pooling matches all three printed percentages**, even when allowing every possible item-missingness pattern and one unclassified valid respondent. The largest candidate below 90.2% is 128/142≈90.140845% (outside the lower rounding boundary 90.15%); the smallest above is 102/113≈90.265487% (outside the upper boundary 90.25%). This strengthens the earlier simple weighted-average check. Rounding and arbitrary subgroup item response counts alone do not resolve the discrepancy under a shared unweighted binary-item definition.

Possible explanations include a different response-category definition across the prose and subgroup table, an analysis subset not represented by the printed subgroup caps, weighting, transcription, or other reporting details. The source's item wording and actual response counts/denominator are necessary to distinguish these. The calculation is not proof of a source error. No corrected rate is supplied. The participation question was Japan-only and a stated preference does not establish eligible enrollment or trial retention.

### Research implications

The invitation-frame analysis shows that similar respondent proportions are insufficient to establish similar sampling-frame or population knowledge distributions. The exhaustive item audit identifies specific denominator/definition questions for interpreting stated willingness. For registry and clinical participation research, preserve numerators, exact item-response denominators, response-category groupings, survey recruitment modes and eligibility/ascertainment definitions. Avoid importing respondent-only willingness percentages as enrollment or retention assumptions.

### Reproduction

Run `python3 reproduce.py` in this directory using the Python standard library. The two source-input CSVs identify the original article sections and table rows. The four generated outputs give frame bounds, a difference sensitivity calculation, item compatibility counts, and all 77 compatible receiving-information aggregate solutions. The combinations are mathematical possibilities, not individual survey records or reconstructed participants. The use of exact rational arithmetic permits rounding-sensitive enumeration without floating-point boundary error. No study dataset is requested or redistributed.

Sources: [Yamada et al., International Survey on Genetic Literacy and Awareness in Patients With Spinal and Bulbar Muscular Atrophy, Neurology Genetics 2026;12:e200336, DOI 10.1212/NXG.0000000000200336](https://doi.org/10.1212/NXG.0000000000200336); [PubMed Central full text, Methods Survey Measures, Results Patient Characteristics/Figure 1, Clinical Research/Table 2, Discussion limitations](https://pmc.ncbi.nlm.nih.gov/articles/PMC12807491/).
