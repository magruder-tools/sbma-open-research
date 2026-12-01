# Japan SBMA certificate-holder age demographics: what explains the ten-year growth?

SBMA Open Research · 1 December 2026

This report uses published aggregate administrative counts. It is exploratory secondary research, not a disease-prevalence study, diagnostic-validation study, or medical recommendation. No patient-level data or family information are used.

## DE-10 — Broad population demographic change does not explain the increase in Japanese SBMA certificate holdings

**Status: Reproducible administrative-data decomposition; clinical ascertainment and causal explanations unresolved.**

The Japanese Ministry of Health, Labour and Welfare (MHLW) administrative series reports holders of designated intractable-disease medical expense certificates (特定医療費（指定難病）受給者証所持者数). Disease number 1 is SBMA (球脊髄性筋萎縮症). The age tables distinguish it from spinal muscular atrophy (disease number 3).

First, we transcribed all 11 annual SBMA age distributions (FY2015 through FY2025). The 9 age-band counts sum to the published total in every year. The original data are official fiscal-year-end snapshots, rather than cumulative enrollment or incident cases. FY2015 means the fiscal year ending 31 March 2016, and FY2025 means the year ending 31 March 2026.

| FY end | Certificate holders | Aged ≥60 | Aged ≥75 | ≥75 share |
|---:|---:|---:|---:|---:|
| 2015 | 1,230 | 785 | 164 | 13.33% |
| 2016 | 1,253 | 814 | 180 | 14.37% |
| 2017 | 1,232 | 821 | 199 | 16.15% |
| 2018 | 1,407 | 901 | 211 | 15.00% |
| 2019 | 1,508 | 946 | 226 | 14.99% |
| 2020 | 1,622 | 1,028 | 231 | 14.24% |
| 2021 | 1,641 | 1,038 | 245 | 14.93% |
| 2022 | 1,697 | 1,078 | 283 | 16.68% |
| 2023 | 1,700 | 1,074 | 281 | 16.53% |
| 2024 | 1,758 | 1,126 | 306 | 17.41% |
| 2025 | 1,783 | 1,140 | 305 | 17.11% |

The number grew by 553 (45.0%) over ten years, but the proportion aged ≥60 was nearly unchanged (63.82% to 63.94%). The ≥75 share increased by 3.77 percentage points and was non-monotonic. Earlier project work DE-03 already documented the age-restriction ceiling and the FY2015/FY2025 totals. The new contribution is the complete annual age series and an explicit population-demography counterfactual.

### Is the increase compatible with national demographic change alone?

We aligned the official population age bands with the certificate categories using the Statistics Bureau population tables for 1 April 2016, 1 April 2019 and 1 April 2026 (one day after each corresponding fiscal-year-end snapshot). The April 2016 and 2026 figures are revised estimates based on the final 2015 and 2025 censuses. The April 2019 values are the final estimates in the September 2019 bulletin, based on the 2015 census. Population figures are rounded to thousands. We used **total residents of both sexes**, not male-only or Japanese-national-only denominators, because the certificate tables do not supply sex or nationality strata. This defines a descriptive administrative ratio and avoids assuming that every certificate corresponds to a genetically confirmed male. It is not an estimated disease prevalence.

| Age band | FY2015 holders per 100,000 residents | FY2018 holders per 100,000 residents | FY2025 holders per 100,000 residents |
|---|---:|---:|---:|
| 30–39 | 0.122 | 0.166 | 0.184 |
| 40–49 | 0.673 | 0.897 | 1.032 |
| 50–59 | 1.928 | 1.951 | 2.466 |
| 60–69 | 2.551 | 2.849 | 3.820 |
| 70–74 | 2.005 | 2.585 | 3.499 |
| ≥75 | 0.985 | 1.153 | 1.424 |

All six age strata from age 30 upward have higher administrative ratios at FY2025 than at either baseline. This finding is not based on extrapolating one year of change.

For each age category g and baseline fiscal year b, define n(b,g) as holders, p(b,g) as resident population and r(b,g)=n(b,g)/p(b,g). The counterfactual 2025 total holding ratios fixed is:

    E(2025|b) = sum_g [r(b,g) × p(2025,g)]

The observed change is separated arithmetically into E(2025|b) − N(b) (the component associated with changes in population sizes across the reported age bins) and N(2025) − E(2025|b) (the residual attributed by definition to differences in the within-bin holder ratios). This is a decomposition, not a fitted statistical or causal model.

| Comparison | Observed holders, baseline → FY2025 | Expected FY2025 if baseline ratios stayed fixed | Population-count/mix component | Within-age-ratio component |
|---|---:|---:|---:|---:|
| FY2015 → FY2025 | 1,230 → 1,783 (+553) | 1,222.52 | −7.48 | +560.48 |
| FY2018 → FY2025 | 1,407 → 1,783 (+376) | 1,392.79 | −14.21 | +390.21 |

Under this specific constant-ratio counterfactual, shifting national population counts across the published age bands would have produced a slightly *lower*, not higher, total number of holders. The change is instead composed of higher age-band-specific holder/resident ratios. Reversing the calculation (holding FY2025 ratios fixed and applying baseline populations) and averaging the two paths yields the same direction: symmetric demographic components of −17.08 (FY2015 comparison) and −17.77 (FY2018 comparison). This is not a precise attribution of a biological effect to ageing or non-ageing factors; the broad age bands, particularly ≥75, conceal within-bin demographic change.

All calculations include the three under-30 age bins, not just the rows displayed in the table. The FY2018 baseline is a deliberate sensitivity check. The national subsidy system underwent a transition after the 2015 law took effect, ending 31 December 2017. Some FY2015 figures therefore reflect different eligibility arrangements. The comparison with FY2018 after a full fiscal year beyond that transition avoids relying solely on the early transitional baseline, but does not eliminate other policy, definition or capture changes.

### What it means and how to use it

- A growing subsidy certificate count is insufficient evidence that disease incidence, true population prevalence, or penetrance has increased. The count depends on clinical identification, registration, eligibility, application and renewal, access, population movement and survival. National age-structure change across these coarse bands does not by itself account for the count growth.
- Current published eligibility materials describe SBMA-specific severity thresholds and an exception for continuing high medical expenses. A subsidy register is consequently a selected administrative population. It may systematically miss affected people with milder disease or without an active certificate. We have not validated historical eligibility or coding stability across the full period.
- The counts are useful for planning evaluation of registry and claims data, including the possible exclusion of older people from age-restricted claims systems. A stronger research design would compare age- and sex-matched unique individuals in independently ascertained diagnosed cohorts and the subsidy and claims systems with harmonized criteria, assess overlap and noncapture, and distinguish new approvals and exited certificates from existing active holders. No estimate of those quantities is supplied here.
- Aggregate figures do not identify who appears in successive fiscal years; a person may recur. These 11 snapshots must not be summed as independent individuals.
- No confidence interval is assigned to the arithmetically reconstructed totals, because they are reported administrative counts, not a random sample of diagnosed SBMA patients. The main uncertainty concerns coverage and definitions. Population figures rounded to the nearest thousand produce negligible numerical precision uncertainty relative to these unresolved ascertainment issues. The original population row totals and the sum of age bins differ by 0–2 thousand due to rounding; the script retains the printed age values without forcing their totals.

The observed growth is a reason to investigate ascertainment and administrative coverage, not to conclude why the underlying number of clinically affected people changed or to infer that the population is becoming intrinsically more susceptible to SBMA.

Sources: [Japan Intractable Diseases Information Center, MHLW annual certificate-holder age tables FY2015–FY2025 (official source index)](https://www.nanbyou.or.jp/entry/5354); [FY2015 age table, page 1](https://www.nanbyou.or.jp/wp-content/uploads/2025/07/2015koufu_age.pdf); [FY2018 age table, page 1](https://www.nanbyou.or.jp/wp-content/uploads/2025/07/2018koufu_age.pdf); [FY2025 age table, page 1](https://www.nanbyou.or.jp/wp-content/uploads/2026/11/2025koufu_age.pdf); [Statistics Bureau December 2016 population bulletin, revised April 2016 age estimates, PDF page 7](https://www.stat.go.jp/data/jinsui/pdf/201612.pdf#page=7); [Statistics Bureau September 2019 bulletin, April 2019 estimates, PDF page 1](https://www.stat.go.jp/data/jinsui/pdf/201909.pdf#page=1); [Statistics Bureau November 2026 revised population annex, April 2026 age estimates, PDF page 7](https://www.stat.go.jp/data/jinsui/pdf/202510-202605.pdf#page=7); [MHLW transitional arrangements after the rare-disease law, through 31 Dec 2017](https://www.mhlw.go.jp/content/10905000/001572526.pdf); [SBMA designated-disease eligibility and severity classification, Japan Intractable Diseases Information Center](https://www.nanbyou.or.jp/entry/234).

### Reproduction

Run `python3 reproduce.py` in this folder or by absolute path, with Python standard library only. The script reads:

- [certificate_age_counts.csv](certificate_age_counts.csv): fiscal-year totals and all 9 bands, source URL and row locator. The published hyphens in these rows are transcribed as zero because their sum reconciles in every year.
- [population_5year_bands.csv](population_5year_bands.csv): total-resident population (thousands, as released), 1 April 2016, 2019, and 2026; five-year groups up to age 74 and directly reported aggregate age ≥75. The report's source links identify the exact pages and columns; the script collapses adjacent five-year groups.

It produces [annual_summary.csv](annual_summary.csv), [decomposition_by_age.csv](decomposition_by_age.csv) and [decomposition_summary.csv](decomposition_summary.csv). Decimal calculations run without network access, include arithmetic assertions, and output six decimals for numerical reproducibility (not clinical precision). The originally reported counts and rounded population cells are retained separately from derived values. No individual records or full source PDFs are redistributed.
