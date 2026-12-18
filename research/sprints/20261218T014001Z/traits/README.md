# Which association is the UCL heatmap testing?

AI-assisted and exploratory. The source is the same discovery analysis used in the earlier BP-10 note. These are internal consistency checks. The new tests below preceded their outcomes, after seeing the earlier headline results. Times are UTC on 18 December 2026.

## P01 · The NIH and UCL statistic columns behave differently

**First result 01:45:48, verified 01:54:34.** In the NIH rows, the ordinary Pearson correlation test reproduces all 320 r, t, P triples at the precision of the workbook. It reproduces none of the 895 populated UCL triples, including 800 protein comparisons and 95 lab rows. The t and two-sided P columns alone fit a unique integer number of degrees of freedom between 1 and 100 for every populated row.

| Comparisons | Rows | Degrees of freedom implied by t and P |
|---|---:|---:|
| NIH protein versus blood traits | 280 | 13 |
| NIH protein versus thigh MRI muscle fat fraction | 40 | 12 |
| UCL protein versus 14 SBMAFRS items, creatinine, CK or ALT | 680 | 14 |
| UCL protein versus six-minute walk | 40 | 15 |
| UCL protein versus AST | 40 | 8 |
| UCL protein versus glucose | 40 | 1 |

The forecast of different degrees of freedom across proteins within a trait failed. The agreement is instead exact within each UCL trait. In contrast, UCL case–control t/P pairs elsewhere in the workbook have widely varying degrees of freedom. The Statistics section describes mixed models for UCL case–control comparisons. It does not supply a full separate formula for the within-case Figure 4 associations. A distinct adjusted statistic could legitimately differ from the plotted r, including in sign. See P10 for a reconstruction. The implied degrees of freedom alone do not determine people or visits.

**Current impact 5/10.** High numerical confidence. Analysts should avoid assigning the UCL P values to ordinary Pearson r tests or pooling them as if they used the same estimator as NIH. Ask for the r definition and the model formula behind each t before making that inference. EDA2R versus creatinine is in worksheet rows 58 (NIH) and 67 (UCL). RGMA versus creatinine is in rows 25 and 1011.

## P02 · A common complete 19-person baseline cannot generate this full matrix

**01:45:05.** Centering 19 common observations makes every variable vector lie in a space of dimension at most 18. A 40-by-20 cross-product of standardized variables can then have at most 18 nonzero singular values. For the UCL protein r values, the nineteenth and twentieth are 0.0218623 and 0.0205110. With entry errors at most 0.0000000005, the entire error matrix has Frobenius norm at most 0.0000000142. Each singular value can change by at most that amount. This excludes an ordinary complete-case Pearson calculation over one common set of at most 19 rows across the whole table. Different subsets due to missing data suffice to break the rank condition. The calculation cannot identify repeated visits.

**Current impact 3/10.** High confidence conditional on the common-row premise. Retrieve pairwise nonmissing counts before using the table as a single covariance structure.

## P03 · The significant 11-protein list and the baseline plots answer different questions

**01:46:00, verified 01:58:46.** Supplemental Figure 5 identifies baseline Pearson correlations between Olink NPX and the walking and stair items of the SBMA Functional Rating Scale. All 22 plotted baseline coefficients are more negative than their Figure 4 counterparts. The differences range from 0.021 to 0.095 using the printed numbers. The eleven proteins are exactly those with both corresponding workbook P values below 0.05.

Even at 19 independent baseline observations, at least **17 of 22** plotted coefficients cannot reach two-sided 0.05 by an ordinary Pearson test. Only NGRN and NDUFS6 could do so for both items. This calculation maximizes |r| within the printed precision and uses the largest reported case count, with no multiplicity adjustment. For the single label shown as −0.4, the conservative half-step is 0.05. At fewer observations, these P values would rise. The authors could have selected the proteins by separate regression tests and illustrated their direction with baseline plots. This fits the evidence and does not invalidate the separate model.

**Current impact 4/10.** High confidence in the arithmetic. For a baseline replication, specify which estimand is being replicated and avoid describing 11 independent baseline Pearson successes. Confirm the actual baseline count and any differing inclusion rules.

## P04 · Some lab triples cannot share one Pearson matrix

**01:45:40, verified 01:58:46.** For any three correlations a, b, c among three variables on identical rows, the correlation determinant 1 + 2abc − a² − b² − c² cannot be negative. This constraint holds even with arbitrary numbers of pooled repeats. In the UCL sheet, ALT–CK–glucose gives −0.36614, AST–CK–glucose −0.27383. For example, the ALT–CK, ALT–glucose and CK–glucose reverse pairs are in rows 128/129, 767/768 and 842/843. Of ten lab triples, two fail. Of 400 protein-plus-two-lab triples, 17 fail. Of 150 function-plus-two-lab triples, 25 fail. Even the mildest failure is more negative than −0.005, well beyond a rounding bound of 6 × 10⁻⁹.

No EDA2R-plus-two-lab triple fails. One RGMA–creatinine–glucose triple fails, but the glucose tests have only one implied degree of freedom and changing subsets is a straightforward explanation. All ten lab pairs duplicated in the opposite order have identical r, t and P values. This refutes the forecast of asymmetry, although symmetric estimates could have been copied between display cells.

**Current impact 3/10.** High confidence. Do not infer a sign error from these failures. The first useful check is the pairwise availability table, especially for glucose and AST.

## Source and replay

- [Tebbenkamp et al., JCI Insight, 2024](https://insight.jci.org/articles/view/176383) and [article PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11383357.1/PMC11383357.1.pdf). Inspected Table 1 on page 3, Figure 4 and Results on pages 7–8, Statistics on page 12 and Data availability on page 13. Discovery UCL had 19 cases, 12 controls and follow-up collection. NIH had 15 cases and 15 controls. These within-case comparisons are distinct from case–control screening.
- [Supplemental PDF](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf), Figure 5 on page 5, inspected and manually read from left to right. The 22 printed r labels are the only manually entered outcomes. NPX denotes log₂ normalized protein abundance. Each item ranges from 0 to 4.
- [Supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 A2:F1222, directly inspected. Column A identifies the protein or lab, B site, C trait, D r, E t, F P. Five empty insulin comparisons in rows 1218–1222 are excluded. Creatinine.Kinase at NIH and Creatine.Kinase at UCL are labeled CK according to the figure. The distinct Creatinine row remains.
- For each candidate d, intersect the source t rounding interval with the interval t = r √(d/(1−r²)) implied by the source r rounding interval. Require a two-sided t probability inside the source P rounding interval on that intersection. Test t and P alone separately. NIH r and t allow ±0.000005. UCL r allows ±0.0000000005, t allows that or half a step at ten significant digits, whichever is larger. UCL P allows half a step at nine decimal places or, below 0.0001, three significant digits. Some UCL cells have substantially more precision. A floating point allowance covers the final digits. The code also inverts the Student distribution as a numerical check.

Use Python 3.12, numpy 2.3.5, scipy 1.17.0, pandas 2.2.3 and openpyxl 3.1.5. Download the original workbook separately and run

    python analyze.py /path/to/jci.insight.176383.sdval.xlsx /path/to/new-results

The script checks the file hash and writes aggregate CSVs. Compare [tests](results/tests.csv), [lab degrees of freedom](results/lab_df.csv), [rank](results/rank.csv), [baseline comparison](results/baseline_comparison.csv), [triplet counts](results/triple_counts.csv) and [incompatible triplets](results/incompatible_triples.csv). No individual data, visit-level metadata or original analysis code were available for these checks.
