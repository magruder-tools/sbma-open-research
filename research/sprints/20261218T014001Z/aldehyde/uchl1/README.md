# How much of the SBMA muscle signal could one mouse explain?

**P59d, g and h · AI-assisted public-data analysis · 18 December 2026 UTC · Preliminary**  
[Reconstruction and rerun](methods.md) · [What motivated the study](../mouse.md) · [Earlier cell mixture check](../../muscle/M02-challenge.md) · [Which nuclei contain the transcripts?](cell-results.md)

**The main disease-associated nuclear population holds up. The size of a second change depends heavily on one animal.** This distinction matters when selecting markers to track after treatment. [Kuo et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13461168/) studied tibialis anterior from three wild-type (WT) and three AR113Q male mice at 52 weeks. The single-nucleus experiment includes no antisense-treated group. The paper's bulk treatment comparison used different mice.

**18 December 2026, 16:59 UTC · Correction to attribution and impact.** The starting project's [ME-13 and QA-05](../../../../biomarker-cross-checks/README.md#me-13--where-eda2r-is-detected-in-mouse-muscle) already reported the Eda2r outside-cluster bound, the matrix discrepancy and higher mutant Eda2r under five filters. Its [input audit](../../../../biomarker-cross-checks/results/qc_audit.csv) includes the component counts, including the two-cell feature filter. Its [methods](../../../../biomarker-cross-checks/METHODS.md#5-public-nucleus-matrices) already account for blank barcode lines. Our first account undercredited these checks. P59d is a replication with additional limits, revised from 5 to **3/10** for incremental value. P59g answers the outstanding question about counts by mouse. P59h adds genotype and equal-animal limits across markers.

## P59g · The published tables reveal how much the mice varied

At 16:41 UTC we predicted that the two spreadsheets could recover animal-level variation. Each cluster has a single allocation compatible with the six sample sizes, two nine-decimal mean fractions and one rounded pooled fraction. **All 17 published test statistics then reproduced within 0.000000005.** We held those statistics out of the calculation. [Methods](methods.md) explain why a different set of starting files matters for independent RNA reanalysis.

| Nuclear group | Range in three WT mice | Range in three mutants | Mean change, percentage points | Leave one mouse out, change in points |
|---|---:|---:|---:|---:|
| Disease-associated 113Q-myo | 0.08–0.29% | 32.63–43.95% | +37.75 | +34.74 to +40.40 |
| High creatine kinase expression, Ckm-hi | 4.37–16.58% | 18.92–40.96% | +21.33 | +15.77 to +26.79 |
| Myotendinous junction, MTJ | 0.93–1.25% | 1.48–8.79% | +3.02 | +0.67 to +4.32 |
| Neuromuscular junction, NMJ | 0.50–0.73% | 0.86–0.93% | +0.30 | +0.25 to +0.37 |

**Near absence in controls.** The recovery gives 34 WT and 3,718 mutant nuclei in 113Q-myo. Each WT sample contributes a few. Kuo Fig 1C–E and the results paragraph describing absence therefore support strong enrichment. A strict zero in WT would disagree with the arithmetic. The small WT fraction may represent fuzzy cluster assignment, background or rare genuine states. No claim that these are diseased cells in controls.

**One muscle–tendon sample warrants a closer look.** One animal accounts for 348 of 439 mutant MTJ nuclei (79.3%). All three mutants still have higher MTJ proportions than any control. Dropping the largest reduces the mean difference by 78%. The published MTJ comparison itself was uncertain (adjusted P=.133). Variable tendon inclusion, repair, isolation or true muscle pathology could each contribute. Save dissection location, tissue quality and junctional histology if using MTJ-related transcripts.

**How many independent observations?** Eleven of the 17 proportions completely separate the two groups, including MTJ and NMJ. With three mice per arm, only 20 allocations are possible. The smallest two-sided exact permutation P for these differences is .10. The published moderated model borrows information across clusters and makes distributional assumptions. Its small P values can be reproduced. The two approaches answer different inferential questions. Several fractions must change together because they sum to one. Changes in recovered nuclei cannot measure absolute fiber loss.

**Impact 6/10.** High confidence in the table recovery conditional on the sample sizes and reported means. Moderate confidence in the importance of the large between-mouse spread. Muscle investigators can prioritize the shared disease-associated shift and record MTJ sampling before treating the whole magnitude of the second change as reproducible. Potential 7/10 if animal-resolved localization in another study separates treatment effects on junctions from wider changes in muscle.

## P59h · How much do marker lists tell us?

Kuo Supplemental Table 3 lists **Uchl1** and **Eda2r** among the 25 highest-ranking MTJ markers. The question is where most positive nuclei actually occur. The [earlier M03 calculation](../../muscle/clusters.py) converts rounded detection percentages into count intervals. Here we add the animal-level constraints.

* **Uchl1.** The MTJ sheet, row 18, implies 137 positives among 625 MTJ nuclei. Across all clusters, 496–522 were positive. The lower limit for the fraction of positives outside MTJ rounds to **72.4%**.
* **Sln.** At least **62.9%** lie outside Ckm-hi and NMJ together, despite enrichment in those groups.
* **Eda2r.** [ME-13](../../../../biomarker-cross-checks/README.md#me-13--where-eda2r-is-detected-in-mouse-muscle) already established that at least **55.2%** lie outside 113Q-myo and MTJ together. We reproduce it. For Map3k14 the analogous minimum outside its listed satellite, fibro-adipogenic and immune groups is **87.3%**.

### A single choice of denominator changes what we can conclude

For Eda2r, the 113Q-myo sheet row 91 implies 1,034–1,037 positives. Only 34 WT nuclei belong to this cluster. Thus at least **1,000** positives must be mutant. In MTJ, 337 are positive but at most 186 are WT. This contributes at least **151** more. Using all reported fractions and their rounding precision gives the following sharp limits for the same summaries.

| Mutant minus WT detection | Pooled nuclei, percentage points | Each mouse weighted equally, percentage points |
|---|---:|---:|
| Eda2r | **+1.19 to +32.52** | **−5.08 to +44.46** |
| Uchl1 | −2.95 to +5.49 | −3.88 to +8.53 |
| Sln | −7.68 to +14.33 | −10.73 to +24.65 |
| Map3k14 | −20.04 to +37.37 | −27.68 to +48.72 |

The ranges are mathematical possibilities given the tables. They are **not confidence intervals**. The lower Eda2r bound with pooling remains +1.10 points if the rounding allowance doubles. When animals carry equal weight, different assignments of positive nuclei to the six animals can reverse the pooled sign. These calculations cannot tell whether those genes occur in the same nuclei, how many protein molecules are present, or whether a signaling pathway is active.

**A broader check.** Among 6,299 reported marker names, the pooled direction is forced for 60, but only nine retain a forced direction when weighting mice equally. Higher detection is required for Gm28653, 5730419F03Rik, Pax2, Sh2d4a and Shroom3, lower for Cacna2d4, Gdap1, Ky and Map2k6. Gm28653 is Linc-md1 in Kuo Fig 2C, a positive check already emphasized by the authors. Marker selection used these data. A forced direction under the constraints gives no statistical significance or independent replication.

**Impact 5/10.** High confidence in the calculation given the denominators and three-decimal detection fractions. Low confidence in any mechanistic interpretation. Use animal-specific detection and abundance for marker comparisons. Cluster enrichment alone is insufficient for localization.

## P59d · The deposited matrices cannot reproduce the full cohort under the published filters

The [GSE305396](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396) archive contains 36,007 matrix columns across six samples. After excluding genes seen in fewer than two barcodes per sample and applying only the stated ≤10% mitochondrial threshold, **at least 1,026 additional eligible barcodes would be needed** to reach the six Table 1 counts. Summing columns first obscures this, since some samples have excess eligible barcodes. Both a Python sparse-matrix reader and an independent C++ count agree.

**Likely explanation to check first.** The paper describes reading raw H5 matrices. GEO supplies a different format and potentially a different barcode universe. One filename includes “RAW”, which on GEO describes an archive of individual files. It does not establish that the matrices include all droplets. Exact equivalence of the starting files is unverified. The summary-table recovery above is independent of this mismatch.

**Original impact 5/10, revised to 3/10 as above.** High confidence in the arithmetic for the inspected files, low confidence about why the inputs differ. For replication one would want the original feature and barcode sets, exact per-sample thresholds, retained keys and cluster assignments. Potential 7/10 only if harmonizing those choices materially changes the interpretation of a biological result.
