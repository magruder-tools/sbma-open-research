# Patient-priority coverage and overlap: functional versus patient-reported outcomes

SBMA Open Research · 1 December 2026 · exploratory secondary evidence analysis

## CO-19 — Important patient-reported themes are not all directly covered by the functional rating scale

**Status: Reproducible descriptive concept crosswalk and conditional aggregate overlap bounds; not a validation study.**

> [!IMPORTANT]
> **Review · 17 December 2026**
>
> “Independent” describes two coding passes on the [same themes and scale items](theme_mapping.csv). Their agreement cannot establish independent cohort replication, patient endorsement, or sensitivity to change. Patient and clinician adjudication remains an [open check](../review-notes.md#co-19).

The original SBMA Functional Rating Scale (SBMAFRS) measures functional impairment through 14 items. The 2023 PRISM-SBMA study of 232 survey participants describes 18 themes, of which 14 were selected for the main subgroup analysis. The 2026 SBMA Health Index (SBMA-HI) development paper and University of Rochester instrument description document a patient-reported measure with 14 named symptom subscales. These instruments address different constructs. The present analysis asks whether the published concepts align, not whether one instrument performs better clinically.

### Explicit theme mapping

We used the 14 selected PRISM theme concepts in Table 3, the original SBMAFRS item/response content in Hashizume et al., Table 1, and the developer's published names of the SBMA-HI subscales. We classified a theme as **direct** if one or more SBMAFRS items explicitly score a core function or symptom belonging to that theme; **partial** if selected functional tasks may reflect the theme but do not directly evaluate the broader construct; **absent** if there is no explicit item for that construct. Direct does not mean comprehensive coverage. The selected themes and instrument contents are paraphrased rather than reproducing item text or proprietary scoring anchors. This is an interpretive structured coding exercise, not a validated psychometric comparison.

| SBMAFRS coverage class | PRISM themes, counted equally | Percentage of 14 selected themes |
| --- | ---: | ---: |
| Direct core-function match | 5 | 35.7% |
| Partial/proxy function | 3 | 21.4% |
| No explicit theme item | 6 | 42.9% |
| Direct or partial combined | 8 | 57.1% |

The five direct matches concern mobility, hand function, swallowing, speech/communication and breathing; regional limb weakness and broad activity limitation receive partial mappings. The six absent concepts are fatigue, social satisfaction, sleep/daytime alertness, emotional well-being, numbness and pain. Some may affect functional performance indirectly, but the scale does not separately identify their severity or impact. A separate AI-assisted reviewer independently coded the same fourteen source concepts without seeing the initial classifications and returned the same 5 direct, 3 partial and 6 absent assignments (14/14 agreement; not independent patient or clinical validation). The reviewer noted that a more restrictive definition requiring a domain-named item could demote hand function and communication. That sensitivity yields 3 direct, 5 partial and 6 absent; the count with no explicit item remains unchanged. Different definitions of directness may otherwise shift categories. The complete row-level mapping and rationale are in [theme_mapping.csv](theme_mapping.csv), making these judgments inspectable and revisable.

All 14 selected PRISM themes have conceptually matching named main SBMA-HI subscales based on the developer's list. This correspondence is expected from the development lineage: the peer-reviewed SBMA-HI paper describes the earlier interviews and international cross-sectional survey of 232 participants as inputs to measure development. It does not constitute independent replication of the symptom priorities, full item-level coverage, validated longitudinal responsiveness, or a recommendation to substitute one instrument for the other. The developer website's count of 223 for its cross-sectional development sample differs from the paper's 232; this audit does not resolve whether selection or reporting explains the difference. We did not access or reproduce licensed SBMA-HI questions or scoring weights.

### Why the coverage gaps cannot be dismissed as uncommon

PRISM reports fatigue as tied for the highest theme prevalence (96.5%), and as the second-highest mean impact among experienced themes (2.20 on its 0–4 impact scale, after mobility at 2.53; broad activity limitation 2.19). This is a published sample-specific signal, not an independent discovery or a population prevalence estimate. The functional rating scale's lack of a separate fatigue item does not imply that fatigue cannot affect its scores.

The four highest reported prevalence themes permit a simple additional conditional calculation. If two percentages p and q are proportions defined over the exact same response universe, their overlap is at least max(0,p+q−100)% and at most min(p,q)%. Allowing both printed one-decimal percentages a half-unit rounding interval gives the following conservative compatibility regions:

| Fatigue jointly with | Conditional lower bound | Conditional upper bound |
| --- | ---: | ---: |
| Proximal leg weakness | 92.90% | 96.55% |
| Walking/mobility limitation | 92.10% | 95.75% |
| Hand/finger difficulty | 92.10% | 95.75% |

The overlap bounds are deterministic under the common-response-universe and ordinary nearest-rounding assumptions, not confidence intervals. Exact theme-specific response denominators and joint classification are not disclosed in the source summaries. If denominators, missingness or rounding rules differ, these numeric bounds need not apply to the enrolled 232 participants. **We cannot claim the number of actual participants with both symptoms, infer patient-level scores, or calculate the fraction of burden missed by the functional measure.** These distinctions matter because symptom-count prevalence and severity are not equivalent.

### Research implications and limitations

The new contribution relative to the earlier internal mapping seed is a public, auditable 14-theme classification with explicit strict/permissive summaries, a check against the SBMA-HI named subscales, and conditional overlap arithmetic. The original survey and newer patient-reported instrument already document the patient burden. There is no new clinical observation, and the mapping does not assess reliability, responsiveness, convergent validity, treatment effects, missingness, floor/ceiling effects or meaningful change. Theme counts are not weights, and the survey's selected themes are not all possible symptoms.

A useful next research question is whether existing longitudinal cohorts with both functional and patient-reported outcomes can quantify their distinct changes and the overlap of high-impact fatigue, pain, sleep and function reports. Independent patient and clinician concept review, exact item-response denominators, and prospectively defined change estimands would be needed to substantiate claims about complementarity. This is a request for research evidence, not a clinical care or treatment recommendation.

### Reproduce

Run `python analysis.py` in this directory. It reads [theme_mapping.csv](theme_mapping.csv), writes [coverage_summary.csv](coverage_summary.csv) and [conditional_overlap_bounds.csv](conditional_overlap_bounds.csv), and prints the counts. Standard-library Python; no network, individual data, or licensed instrument needed to reproduce the disclosed descriptive calculation.

Sources: [Alqahtani et al. PRISM-SBMA, DOI 10.1212/CPJ.0000000000200213](https://doi.org/10.1212/CPJ.0000000000200213) ([public source PDF](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa), Table 3, Figure 1, Results, Methods); [Hashizume et al. original SBMAFRS validation, PMID 25913211](https://pubmed.ncbi.nlm.nih.gov/25913211/) ([original Table 1 reproduced by the Italian registry](https://www.registronmd.it/wp-content/uploads/2016/11/SBMA-FRS.pdf)); [University of Rochester SBMA-HI instrument summary, named subscales](https://www.urmc.rochester.edu/chet/our-expertise/outcomes/spinal-bulbar-muscular-atrophy-health-index); [Alqahtani et al. 2026 SBMA-HI development paper, DOI 10.1080/21678421.2026.2620454](https://doi.org/10.1080/21678421.2026.2620454).
