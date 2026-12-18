# Detection differs across sites for hundreds of assays

AI-assisted, preliminary · 18 December 2026 UTC · [P14 discovery curves](../) · [P19 repeated targets](../../als_effects/) · [R02 varying limits](../rank/)

**A 53% versus 100% detection difference is surprisingly common here.** Among 2,914 matched targets, 235 have every reading above the limit at UCL and at most 16 of 30 at NIH. RGMA and ART3 are two of them. On 26 targets the contrast reaches **100% versus zero**. That extreme is very hard to explain by changing the proportion of cases or counting repeat visits, even allowing very few distinct UCL donors. Verify the site-specific meaning of the `AboveLOD` column before treating detection rates as transferable, comparing thresholds or censoring values in a replication.

This comparison concerns **the proportion above an assay limit**. Neither low detection nor a site effect in detection proves a biased disease contrast. The two discovery groups may differ in severity, matrix, storage, handling, calibration and software. A plate-specific rule can change thousands of flags together. A poorly measured protein can still carry a recognizable signal, including below a conventional limit.

## R10a | Independent benchmark

**Forecast 11:02, result 11:03.** Both RGMA and ART3 were expected to have less than 10% below detection and at least median duplicate precision in UK Biobank (UKB). Both pass. The other three comparisons provide context. The NIH and UCL columns count records, under the [P06 denominator interpretation](../). The UKB column gives percentages **below** the limit. No participant-level UKB data were used.

| Target | NIH above / 30 | UCL above / 63 | UKB below | UKB median CV | UKB ST3 row | SBMA NIH / UCL rows |
|---|---:|---:|---:|---:|---:|---:|
| RGMA | 16 | 63 | 0.022% | 4.18% | 2294 | 65 / 131 |
| ART3 | 16 | 63 | 0.031% | 5.54% | 189 | 27 / 13 |
| MSTN | 19 | 63 | 0.074% | 9.08% | 1784 | 86 / 272 |
| EDA2R | 30 | 63 | 0.034% | 3.72% | 889 | 66 / 168 |
| HSPB6 | 30 | 63 | 0.041% | 3.63% | 1312 | 31 / 6 |

The full UKB table has 2,941 assays with median duplicate CV 6.67%. The duplicate statistic describes precision among the samples used there, with no guarantee of precision for the low SBMA observations. Protein levels, assays and processing can differ. The UKB supplement describes triplicate negative controls per assay per plate, separate plate controls and distinct normalization steps. Its 88 test wells per plate could fit either cohort alone. NIH plate allocation is unknown.

## R10b–d | Which part of the panel changes?

**Forecast 11:02 and 11:06, result 11:07.** UCL detection was expected to be at least 30 percentage points higher twice as often as the reverse. The overall result falls short. Detection rates differ considerably in both directions. The forecast fares much better among targets that UKB measured reliably by this specific criterion.

| Panel subset | Targets | Mean NIH above | Mean UCL above | UCL higher / lower by ≥30 points | Higher / lower by ≥40 | UCL all, NIH ≤16 | UCL all, NIH zero |
|---|---:|---:|---:|---:|---:|---:|---:|
| Matched | 2,914 | 72.49% | 79.21% | 562 / 333 | 383 / 260 | 235 | 26 |
| Both absolute t < 1 | 664 | 65.86% | 69.12% | 139 / 119 | 95 / 92 | 54 | 10 |
| UKB below < 1% | 1,714 | 81.58% | 99.53% | 401 / 4 | 275 / 3 | 211 | 22 |
| Both restrictions | 310 | 78.06% | 99.64% | 93 / 1 | 57 / 0 | 46 | 9 |

Weak t statistics are an imperfect comparison. Conditioning on them selects on the same noisy signal. A difference across sites persists even there. Restriction to UKB high detectability also introduces a ceiling. UCL and UKB agree quite well in that range.

- The mean **absolute** gap over the full panel is 22.87 percentage points, versus a net UCL excess of 6.72 points. UCL is closer to the UKB fraction on 1,904 targets and NIH on 465, with 545 ties.
- On 1,935 undiluted assays the ≥30-point counts are 302 / 321. On the 979 diluted assays they are 260 / 12. Panel rates of a ≥30-point UCL excess range from 44/364 in Oncology II to 98/366 in Cardiometabolic, over twofold as forecast. Dilution, target concentration and panel are related. There is no isolated causal estimate of dilution here.
- For the 401 targets lower in SBMA at both sites the ≥30-point counts are 103 / 55. In a mixture with fixed detection by disease status, moving from 15/30 cases to 49/63 changes expected detection by at most 27.78 points. When cases are less detectable this change goes *against* a UCL increase. This comparison permits sampling variation and does not equate lower mean abundance to lower probability above a threshold.
- Check the workbook directly for examples with zero NIH and full UCL detection. C3 has rows 978 / 5680, ITGB2 3159 / 4472, ITGA5 5088 / 4401, FGF23 5389 / 2395 and TSHB 4674 / 4562. The reverse direction also occurs. On 34 targets NIH reports all and UCL no more than 33 of 63.

**Current impact 4/10 for R10a and 6/10 for R10b–d.** High confidence in the counts, lower confidence in the site comparisons as a description of actual assay sensitivity. The immediate decision is to check the detection calculation across the full assay panel before interpreting a focal discrepancy as disease-specific.

## R11a–b | Allow arbitrary division of failures between cases and controls

**Forecast 11:06, result 11:07.** Drop the record denominator at UCL. Suppose 100% represents at least one prespecified measurement from each of u distinct cases and v distinct controls, all above the threshold. Use only that measurement. Suppose the 15 + 15 NIH observations represent distinct people. Under a strict null that the sites are exchangeable within each disease group, condition on the total number m of low observations and on the unknown number a among cases. The exact one-sided probability all low readings fall at NIH is

    [C(15,a) / C(15+u,a)] × [C(15,m−a) / C(15+v,m−a)].

C denotes a binomial coefficient. Maximize over all possible allocations a. This test needs neither a common numerical assay cutoff nor a guessed split of NIH observations. It requires **the same probability of being called low** in each site within a disease group, independent individuals and exchangeable group sampling. A different detection convention, nonrandom selection of the UCL rows, shared plate error or important clinical differences could break these assumptions.

| Distinct UCL cases / controls | Largest P with 14 low | × 40 | × 2,923 | Largest P with 11 low |
|---|---:|---:|---:|---:|
| 19 / 12 | .00001152 | .000461 | .0337 | .000220 |
| 17 / 12 | .00001601 | .000640 | .0468 | .000275 |
| 15 / 12 | .00002443 | .000977 | .0714 | .000361 |
| 12 / 12 | .00005251 | .002100 | .1535 | .000629 |
| 8 / 8 | .00068898 | .027559 | 1 | .004425 |

With 19 / 12 and m = 14, the worst allocation is five case and nine control failures. For **either direction** across 2,923 common proteins a doubled Bonferroni bound is .0674. These are diagnostic calculations after observing RGMA and ART3. The selection of these targets and of this contrast limits a confirmatory reading. For 11 failures as in MSTN the one-direction full-panel bound is .644.

**Post hoc link to R02.** With 19 / 12 and 14 low, if at least eight failures are among cases the two-direction full-panel bound is at most .0351. Larger values would require at least eight detectable NIH cases. Under the [R02 measurement model](../rank/) this would also require effective detection limits with a span ≥.2592 log₂ units under either axis interpretation. Under a common NIH cutoff [the area alone](../) gives ≥11 failures among cases and a bound of .00434. The link to spans is sensitive to the dispersion model. It is unnecessary for the first table.

## R11c–d | A check on the entire pooling assumption

**11:07–11:11, post hoc after the count of 235.** Use the largest probability above over every m ≥14, which occurs at 14. Summing over all 2,914 assays, the strict null predicts at most **.0336** such targets at 19 / 12. It predicts fewer than 10⁻¹³ with all 30 NIH observations low and all UCL observations high. Even if UCL supplied just four independent cases and four independent controls, the latter expectation is below .000194. These bounds on expected counts require **no independence between proteins**. The [table](multiple.csv) also divides each expectation by the observed count to give a Markov upper bound for that particular tail. Thresholds and direction were selected in part from the same data. The two tails and several coverage scenarios are sensitivities, not independent tests.

**Impact 5/10 for R11a–b, 6/10 for R11c–d.** Strong evidence against naive pooling given accurate reporting of the fractions. The calculations do not distinguish a true sensitivity difference from different indicator definitions. **Potential 7/10** if harmonization changes candidate selection or the within-case association. An efficient first audit uses the nine complete-split targets meeting both restrictions above, ITGB2, ITGB5, BGLAP, ECM1, DPEP2, BMP4, GDF2, ITGA5 and MAMDC2, plus the five focal proteins. For each site compare original flags, numeric limit, normalization scale, plate, matrix and post-processing rule. Confirm how many independent samples contributed. Repeat measurement with blinded shared material if necessary.

### Sources and replay

1. [Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383) Table 1, Figure 2 and Methods pp. 11–12, [workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) `Fig2 B.D+Fig3`, A3:H5864, E for t and H for percentage above. H is exactly compatible with the 30 and 63 grids on all matched rows within 10⁻⁹ percentage point. The paper mentions both plasma and serum. Matrix allocation to sites is unresolved.
2. [Sun et al., Nature 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/) Extended Data Fig. 1a, [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM1_ESM.pdf) pp. 5–9 and Fig. S8, [tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx) ST3 A4:N2944. Columns K and M are fractions, L a percent. Treating K as a fraction reproduces the supplement's 1,894, 1,981 and 2,154 assays with fewer than 5%, 10% and 30% below detection. UKB estimates include a very different population. Treating one minus the fraction below as the fraction above ignores any exact equality at the threshold.

Both workbooks and the methods were inspected. Match 2,923 common SBMA targets by exact assay name to ST3 C. Two names lack an exact match, TNFSF9 and TOM1L2. Remove six repeated UKB target names ([P19](../../als_effects/)) and GLIPR1, with 99.4% QC failure in UKB. This leaves 2,914. A name does not prove an identical reagent. `d` in the [focal table](focal.csv) is 630 times the UCL minus NIH fraction.

Use Python 3.12, openpyxl 3.1.5 and numpy 2.5.5. Download the two unmodified workbooks separately.

    python -B panels.py data.xlsx sun.xlsx
    python -B xmlcheck.py data.xlsx sun.xlsx
    python -B test.py

At 11:12 direct XML and decimal arithmetic confirmed all four subgroup counts and both directions at both cutoffs. Direct allocation on small artificial groups verified the probability formula. See [panel results](panels.csv), [panel by dilution](blocks.csv), [every allocation](allocations.csv), [coverage scenarios](coverage.csv) and [count bounds](multiple.csv).
