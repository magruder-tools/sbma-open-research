# B06 · Does the Ulm cardiac cohort show normal androgen sensitivity?

*18 December 2026 · AI-assisted secondary analysis of published summaries. Provisional, for independent checking. No clinical recommendations.*

**The published hormone table cannot support the claim that all 28 indices were normal as written.** The printed average is outside the range allowed by its two components. An earlier thesis apparently describing the same study also constrains the spread of the index. If all indices were below the stated cutoff, even the printed standard deviation would be too large. A mass-to-molar conversion is a testable explanation. The true count remains unknown.

The distinction matters when asking whether hormonal compensation accompanies ECG findings in spinal and bulbar muscular atrophy (SBMA). Treat the reported zero as unresolved in evidence syntheses. Ask for a unit-checked aggregate rerun before using it to argue that this cohort had a different endocrine phenotype.

## Sources behind the check

[Steinmetz et al., J Neurol 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9217903/#Tab2), Table 2 and the adjacent Blood biomarkers text, p. 3693, report the following. Here T means total testosterone and LH means luteinizing hormone. The table defines the androgen sensitivity index (ASI) as LH in IU/L times testosterone in nmol/L.

| Measurement | Mean ± SD | Article reference | Flagged |
|---|---:|---:|---:|
| T, µg/L | 5.59 ± 2.07 | 1.93–7.40 | 6/29 high |
| LH, IU/L | 7.91 ± 3.02 | 1.70–8.60 | 8/28 high |
| ASI, IU·nmol/L² | 44.6 ± 25.9 | <138 | 0/28 |
| Sex hormone-binding globulin (SHBG), nmol/L | 60.3 ± 21.1 | 4.0–15.2 | 8/29 high |

[Steinmetz’s 2021 Ulm dissertation](https://doi.org/10.18725/oparu-37992), §2.2 p. 12, Table 7 pp. 22–23 and Appendix p. 58 under Tabelle 7, gives the study’s earlier laboratory ranges. Printed page numbers are ten below the PDF page numbers. The study site, 30 participants, ethics number 222-15 versus 222/15, and several marker means and denominators match. Analyze the reports as overlapping. Exact specimen identity across versions remains unverified.

- T was 5.59 µg/L, range 2.41–10.5, n=29. LH was 7.91 IU/L, range 2.59–14.6, n=28. The appendix gives the same T and LH reference ranges as the article.
- SHBG was 60.28 nmol/L, range 23.32–97.4, n=29. The appendix gives **20.60–76.70 nmol/L**. The thesis lists prolactin separately.
- The [Ulm clinical chemistry catalogue](https://www.uniklinik-ulm.de/zentrale-einrichtung-klinische-chemie/leistungsverzeichnis-1.html) supplies a cross-check. Each of its linked sheets gives units and reference values on p. 2. Testosteron ID 34069, revised 2023, gives ng/mL × 3.47 for nmol/L and the article’s testosterone interval for men aged ≥50. One µg/L equals one ng/mL. [NIST](https://webbook.nist.gov/cgi/cbook.cgi?ID=C58220&Units=SI) gives molecular weight 288.4244, implying a factor of 3.467113. SHBG ID 34061, revised 2024, gives 18.3–54.1 for men aged 20–49 and 20.6–76.7 for men aged ≥50. Prolactin ID 34052, revised 2024, gives **4.0–15.2 µg/L for men**, the numbers on the article’s SHBG line in a different unit. Male LH and FSH intervals also match the article. These local sheets postdate enrollment in 2016–17. The numerical match suggests a row to check and cannot identify the cause or a particular patient's applicable interval.

## What is identified?

1. **Mean.** Take all 28 LH measurements as paired with 28 of the 29 testosterone measurements. Allow any pairing and any unmatched testosterone. Even after allowing rounding and either SD divisor, the mean of the converted products is enclosed by **128.45 to 178.32**, using the NIST and Ulm conversion factors. The printed 44.6 is incompatible. This calculation uses the article alone for the measurements. It allows negative correlation and does not equate the mean of products to the product of means.
2. **Spread.** Separately assume the thesis’s T and LH ranges apply. Discard the printed ASI mean. If every converted product is below 138, its SD must be **≤24.625**, below even 25.85, the smallest value that can round to 25.9. Adjusting only the average cannot fix the discrepancy.
3. **Conversion scenario.** Suppose 44.6 ± 25.9 summarizes LH times the mass concentration of T before conversion. Then multiplying by 3.47 gives **154.76 ± 89.87** in the stated units. At the article’s threshold, **2 and 26 of 28** are both achievable extremes. Either the thesis component ranges or a count of zero against the unconverted numerical threshold suffices for the outer bounds. Separate synthetic feasibility checks satisfy both assumptions together, including individual marker means, SDs, ranges and high counts. This is a conditional mathematical range. It supplies no prevalence estimate.
4. **Competing explanation.** If both printed product moments are set aside, zero high indices is feasible even with the reported marker ranges and counts. It requires a substantial negative paired association, with correlation ≤−0.459. A summary transcription error, a different subset or visit, a different index calculation or a units error could each change which checks apply. The public summaries do not select a unique repair.
5. **SHBG.** The article’s mean and SD alone require ≥24 of 29 above 15.2. All 29 exceed it if the earlier range applies. Eight high values **are** compatible with the earlier upper limit of 76.70, the earlier minimum, maximum and mean, and the later SD. This supports checking the printed interval while retaining the count as a possibility.

[Mathematical details and reproducibility](METHODS.md) · [Source URLs, versions and hashes](results/sources.tsv) · [Timing and forecasts](FORECASTS.md) · [ECG source check B05](B05.md)

## What the hormone evidence can test next

[Querin et al., JNNP 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975824/#JNNP2015311305TB2), pp. 811–812 and Table 2, used the same numerical SI cutoff in Italy. Their ASI was 135.17 ± 99.6 with 26/73 above the reference range. Their component and product means imply a positive same-sample covariance under the stated definitions. Different ascertainment, assays and cohorts preclude inferring the Ulm result from that sign. An earlier [German study](https://doi.org/10.1007/s00415-018-8790-2) reported 48% elevated in its abstract. It shares investigators. The abstract alone cannot harmonize definitions or establish independence.

The Ulm dissertation’s Table 11, p. 28, gives a limited check on the biological premise. Testosterone averaged 5.68 versus 5.41 µg/L in the groups with and without the thesis-defined ECG abnormalities, 19 and 10 tested. With the article’s total T SD and shared measurements, the implied binary-group correlation is about **0.06**. Even the largest possible absolute Welch statistic under those margins is below 0.48. Unknown within-group variability, selection for MRI eligibility and the broad ECG category limit the inference. The thesis table cannot identify the joint ASI–ECG relationship, Brugada-specific effects or event risk.

**Most useful release from the study team.** Confirm the measurement occasion, assays, age bands and paired n. Recalculate the paired means, SDs, product mean, threshold count and T–LH covariance with units attached. Confirm which comparison limits generated the SHBG count. If disclosure rules allow, give an aggregate comparison by prespecified ECG morphology and acquisition method. This separates the question of endocrine feedback from a possible association with a particular ECG finding. The ASI is a surrogate and cannot by itself show androgen receptor activity in heart tissue.

**03:22–03:30 UTC. Current impact 6/10.** Endocrine and cardiac researchers should withhold the all-normal index rate when comparing cohorts. Confidence is high in the arithmetic under common measurements, moderate that the earlier tables describe the same blood work, and low about the procedure actually used. Potential 7/10 if harmonized paired measurements establish whether androgen resistance changes how ECG associations should be stratified. No individual treatment conclusion follows.

[Additional check in a Japanese SBMA cohort](JAPAN.md) · B06a, 18 December 2026, 06:16 UTC.
