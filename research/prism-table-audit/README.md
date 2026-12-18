# PRISM-SBMA quantitative table consistency audit

**Date:** 2026-12-01. Independent, AI-assisted secondary analysis of published aggregate counts. This is not a correction issued by the source journal.

## CO-16 — Three count–percentage inconsistencies in PRISM-SBMA

**Status: Reproducible aggregate cross-check; source-author clarification outstanding.**

> [!IMPORTANT]
> **Review · 17 December 2026**
>
> Use the [reviewed rows](rows-reviewed.csv) and [reviewed audit](audit-reviewed.csv) for employment categories. [Table 1, p. 3](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa#page=3) identifies 47 on disability, 4 neither working nor on disability and 83 retired. The [original rows](rows.csv) and [original audit](audit.csv) preserve our earlier label errors. This update leaves every numeric field intact. The three separate arithmetic questions below remain open. See [reproduction instructions](../review-notes.md#reproduce-the-checks).

PRISM-SBMA [1] reports patient-reported disease impact in an international sample of 232 people. We independently transcribed 41 printed count–percentage pairs from eight blocks in Tables 1 and 2 and tested whether the counts could yield the printed percentages at plausible block denominators. Three pairs cannot be reconciled with any tested denominator, even allowing either standard rounding or truncation at the displayed precision.

| Source locator | Printed count | Printed percentage | Percentage implied by count and plausible denominator |
|---|---:|---:|---:|
| Table 1, employment, other category | 7 | 7.3% | 3.02–3.03% |
| Table 2, first location of symptomatic weakness, speech | 4 | 17% | 1.72–1.74% |
| Table 2, breathing, noninvasive ventilation under 16 h/day | 22 | 0.5% | 9.48–9.52% |

All other 38 checked pairs individually permit at least one denominator and display rule consistent with the printed numbers. Excluding the anomalous rows, the remaining employment pairs have a shared compatible denominator of 232, the initial symptom pairs 230, and the breathing pairs 231. This strengthens the case that the anomalies should be clarified rather than explained by routine rounding.

### Why the breathing discrepancy matters

The printed breathing counts describe 207 participants in the unassisted category, 22 in the specified noninvasive ventilation category, and two in the tracheostomy category. If those counts are correct and represent mutually exclusive responses, the latter two categories together account for 24/231 (10.39%) of the represented responses. With one additional enrolled participant unclassified, the analogous enrolled-sample bounds are 24/232–25/232 (10.34–10.78%) under the extreme missing-status assumptions. This is a count-based reconstruction in a selected self-report cohort, not an estimate of the prevalence of assisted ventilation across all people with SBMA. Do not cite the printed 0.5% as though it reconciles with the adjacent count of 22.

### Method and limitations

The enclosed source-value table identifies rows by table/block and their order; neutral numeric labels are used for non-focal categories. Denominator constraints are conditional on the printed counts, the study-wide sample of 232 and the mutually exclusive nature of the tabulated response categories. For blocks with explicit omitted-response percentages, the displayed counts sum to 232. For the first-symptom and speech blocks, two omitted responses have no printed percentage, yielding plausible denominators 230–232. For the employment and breathing blocks, displayed counts sum to 231, yielding plausible denominators 231–232. Ethnicity is checked separately from race; the country block is excluded because the final low-frequency-country grouping is not unambiguous as a mutually exclusive person count.

For an integer denominator d and a percentage printed to unit u (e.g. u=0.1 for one decimal place), the check accepts either conventional nearest rounding to the displayed number or truncation. This deliberately permissive screen avoids treating small display-level differences as material contradictions. The audit flags inconsistencies, not definitive corrected values. Counts themselves, category definitions, transcriptions, special denominators or the published percentages could be wrong. This work does not have participant-level records and cannot adjudicate which number is authoritative. The noninvasive ventilation discrepancy had been noted during earlier internal checking; the new contribution is the systematic block-level cross-check, two other flagged entries and a reproducible calculation of the conditional assisted-breathing fraction.

Run `python analysis.py` in this directory with Python 3. It reads `rows.csv`, writes `audit.csv` and prints the checks captured in `results.txt`. The audit uses only aggregate published values. Independent verification of the original tables and any journal corrections is invited before these conditional reconstructions are used in clinical literature.

Sources: [Alqahtani et al., PRISM-SBMA, Neurology Clinical Practice (2023), DOI 10.1212/CPJ.0000000000200213](https://doi.org/10.1212/CPJ.0000000000200213); [public source PDF hosted by Kennedy's Disease Association, Tables 1–2, printed pp. 3–4](https://kennedysdisease.org/file_download/d1574975-3418-4b79-ae29-14887a0ca1fa).

[1] Alqahtani et al. PRISM-SBMA Study. Neurol Clin Pract. 2023;13:e200213. Tables 1–2 and methods (questionnaire and breathing categories).
