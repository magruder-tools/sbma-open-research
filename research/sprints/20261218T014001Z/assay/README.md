# What the discovery ROC curves say about visits and detection

AI-assisted exploratory analysis. All times refer to 18 December 2026 UTC. The evidence comes from [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), their [supplementary figures](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf) and their [supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx). These are multiple views of the same two SBMA discovery cohorts. No new clinical cohort or treatment result is reported.

**Practical conclusion.** A protein can separate cases from controls while most case specimens fall below the assay's detection limit. Verify counts separately for cases and controls, with a separate count for the MRI subset. For AUCs, state how many observations belonged to each person, which visits were used and whether each person received equal weight. These checks matter even when the published ranks look very strong.

## P06 · AUCs at UCL appear to use more records than the stated person counts

**Forecast 01:46:37, refined 01:48:16, result 02:03:57.** Table 1 reports 19 people with SBMA, 17 with follow-up samples, and 12 cross-sectional controls at UCL. The red curves in Supplemental Figure 2 instead follow an empirical grid with **14 horizontal and 49 vertical divisions**. The corresponding NIH grid is 15 by 15, in line with its 15 controls and 15 cases.

| Check | UCL | NIH |
|---|---:|---:|
| Smallest horizontal grid fitting internal vertical segments | 14 | 15 |
| Smallest vertical grid fitting internal horizontal segments | 49 | 15 |
| Compatible internal vertical / horizontal segments | 130 / 130 | 110 / 117 |
| Maximum error in those coordinates | 0.69 pixels | 0.67 pixels |
| Published AUC labels reproduced to three decimals | 40/40 | 40/40 |
| Workbook percentages above detection on the corresponding 63- or 30-record grid | 2,922/2,923 | 2,923/2,925 |

For a standard unweighted empirical ROC, an AUC is the number of favorable case–control comparisons plus half of the cross-class ties, divided by the number of pairs. With 12 controls and 19 cases, just 20 of 40 UCL labels fit even allowing that half-credit rule. Without ties 14 labels fit. With 14 by 49, all 40 labels fit without ties. Area labels alone are insufficient to choose the larger grid, as even 12 by 51 fits all 40 if ties are allowed. The independent pixel coordinates distinguish those interpretations.

The curves descend as the horizontal axis increases despite its label of false-positive rate. We read them as sensitivity against increasing specificity. Horizontal spacing represents controls and vertical spacing represents cases under this interpretation. Reversing class assignment is tested separately at NIH where the two grids have equal size. At UCL the proposed assignment reflects the larger longitudinal case group.

**What is and is not identified.** The curves and AboveLOD data strongly support a record-level analysis. A larger multiple of a grid, weighting, nonstandard curve construction, a different sample set, technical replicates or an alternative group definition could yield similar displays. It is unknown why a grid of 14 appears alongside 12 reported controls. These curves do not prove that 49 case rows were repeated visits or that all 19 baseline specimens were included. The detection grid has three exceptions overall, NIH SCRIB and IL6 and UCL TNF. Averages across multiple assays could cause such exceptions, but the reason is unknown.

**Current impact 5/10.** High confidence in the grid and AUC arithmetic, moderate in the proposed group interpretation. Earlier project note CO-10 clarified that the mean discovery AUC concerns individual proteins. P06 additionally asks the investigators to reconcile the number of records against people before treating these as baseline AUCs.

## P13 · Which AUCs could survive choosing only baseline records?

**Forecast 02:04:44, first result 02:05:01.** Suppose the red curves are ordinary unweighted rankings of 14 control and 49 case records without cross-class ties. Also suppose the 12 control and 19 case records sought are subsets of those rankings. Taking *any* such subset keeps **27/40** proteins above AUC 0.80 and **22/40** above 0.90. The mean of the 40 individual AUCs is then at least 0.8526, versus approximately 0.940 for the full red rankings.

| Marker | UCL full AUC | Any 12 controls, 19 cases | All 14 controls, any 19 cases | Equal case weights, 14 controls |
|---|---:|---:|---:|---:|
| EDA2R | 0.891 | 0.794–1.000 | 0.823–0.936 | 0.872–0.901 |
| RGMA | 0.873 | 0.675–1.000 | 0.722–0.992 | 0.818–0.891 |
| ART3 | 0.993 | 0.978–1.000 | 0.981–1.000 | 0.981–0.994 |
| HSPB6 | 0.999 | 0.996–1.000 | 0.996–1.000 | 0.996–0.999 |
| MSTN | 0.800 | 0.478–1.000 | 0.545–0.996 | 0.732–0.828 |

Ranges are rounded for display. In the last column, assume 19 cases with 17 contributing 1–2 follow-ups and 49 records total. This implies 13 people with three, four with two and two with one record. Give each person the same weight and split it equally over their records. The CSV also considers two hypothetical patterns for 14 control records from 12 people, either two doublets or one triplet. They are scenarios only. The study describes control collection as cross-sectional.

These extrema are sharp for each separate ranking under the stated assumptions, without matching people or visits. The most favorable or unfavorable subsets for different proteins need not coincide. These are deterministic limits in selected discovery rankings, with no guarantee of similar performance in a new cohort. An AUC near 1 can still result from one cohort's preanalytical differences. No combined classifier was tested.

**Current impact 4/10.** High conditional confidence. The results suggest which markers merit clean baseline validation even after an unfavorable record selection. Verify with an actual one-person, one-baseline analysis and a separately collected comparison group.

## P14 · Strong separation can coexist with few measurable SBMA cases

**Forecast 02:06:06 following a visual RGMA check, first result 02:06:41, orientation sensitivity 02:09:23.** The NIH workbook gives 53.33% above the limit of detection (LOD) for both RGMA and ART3. With 30 records this is 16 total. Both proteins are lower in SBMA. If the ranking uses the same specimens and one common monotone threshold per protein, the published AUCs alone restrict how those 16 could split between groups. Reading the full steps narrows the split further.

| NIH protein | Above LOD in 30 | Possible cases above using AUC only | Cases above from steps, primary / swapped axes | AUC | AUC tying all low readings | Arbitrary order of low readings |
|---|---:|---:|---:|---:|---:|---:|
| RGMA | 16 | 1–4 | 2 / 3 | 0.938 | 0.918 | 0.889–0.947 |
| ART3 | 16 | 1–3 | 2 / 2 | 0.973 | 0.949 | 0.920–0.978 |
| MSTN | 19 | 4–6 | 5 / 6 | 0.911 | 0.889 | 0.867–0.911 |
| EDA2R | 30 | 15 | 15 / 15 | 0.924 | 0.924 | 0.924 |
| HSPB6 | 30 | 15 | 15 / 15 | 0.960 | 0.960 | 0.960 |

The last two columns use the primary axis interpretation. Under the swapped interpretation the worst RGMA AUC is 0.858. Under either step interpretation, most case signal for RGMA and ART3 is below a putative shared threshold. If the 14 imaging observations are a subset of these 15 cases, at most three could be above that RGMA threshold by the step calculation, or four by the area calculation alone. At UCL the worksheet gives 100% for RGMA, ART3, MSTN, EDA2R and HSPB6. This difference deserves a direct check of assay matrix, batch and LOD handling.

**Important limitation.** These are conditional deductions, not reported detection counts. If cutoffs vary by plate, matrix or preprocessing, if rankings used adjusted or imputed values, or if the ROC and AboveLOD samples differ, the deductions may fail. A separate [Olink Explore 3072 comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC12586489/) describes determining LOD during each run using negative controls under Methods, “Antibody-based proteome profiling.” The SBMA paper's Methods on page 12 describe plate controls and an analysis report available on request. They do not establish a common threshold or the number of runs. A below-LOD reading can contain information. Its precision needs independent assessment.

**Panel screen.** After allowing arbitrary rearrangement of readings below each shared LOD and the unfavorable UCL selection of 12 by 19, 19 of 40 proteins still exceed AUC 0.90 at both sites. Only four have 100% AboveLOD at both sites, DTNB, EDA2R, HSPB6 and THOP1. **HSPB6** alone meets both conditions. These thresholds were selected after inspecting the published data. HSPB6 is also elevated in ALS and responds to exertion in other myopathies, so this is a candidate for assay and timing controls. See [the ALS study's Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12532604/) and [the exercise study's Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12093346/).

**Current impact 5/10, potential 6/10.** High confidence in the arithmetic under a common threshold, lower confidence that this assumption held. The immediate decision is whether to require confirmation with a sufficiently sensitive assay before advancing a quantitative within-case RGMA endpoint. The smallest additional evidence is actual numbers above LOD by group and among MRI participants, plus the threshold and plate rule. Reanalyze with a validated lower-range assay and show whether the within-case trend persists. None of these calculations provides evidence of benefit from targeting a protein.

## How to reproduce

The authors' article, workbook and figures were inspected directly. See Table 1 on PDF page 3, Figure 2 and case counts on page 4, ROC discussion on page 5 and Methods on pages 11–13. Supplemental Figure 2 is on supplemental PDF page 2. Workbook sheet `Fig2 B.D+Fig3` has protein, site, log₂ contrast and AboveLOD percentage in A, B, C and H. NIH / UCL row pairs are RGMA 65 / 131, ART3 27 / 13, EDA2R 66 / 168, MSTN 86 / 272 and HSPB6 31 / 6.

Download the unmodified [workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) and [supplemental PDF](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf) separately. Use Python 3.12, numpy 2.3.5, scipy 1.17.0, pandas 2.2.3, openpyxl 3.1.5, Pillow 13.0.0 and Poppler pdfimages 25.03.0 in a writable working directory.

    python analyze.py /path/to/jci.insight.176383.sdval.xlsx /path/to/jci.insight.176383.sd.pdf /path/to/new-results

The script verifies SHA-256, extracts the native 4,252 × 2,011 image in a temporary directory and saves only aggregate summaries. See [grid geometry](results/roc_geometry.csv), [area comparisons](results/auc_lattice.csv), [detection grid](results/detection_grid.csv), [selection bounds](results/rank_sensitivity.csv) and [detection sensitivity](results/detection_sensitivity.csv). Exact rendering may depend on the PDF reader and color mapping.

### Image checks and failed readings

Gridlines locate the 40 panels. Color channels distinguish red UCL from blue NIH. Separate vertical and horizontal segments, omit axis boundaries and mask the lower-left labels. An initial 75%-width text mask left 25 spurious red vertical segments together at its border. Expanding the mask to 81% and 84% removes those fragments and gives identical counts. Check integer grid sizes from 2 through 80, using a maximum one-pixel error.

For each unit horizontal interval, estimate its height from a five-pixel strip at the midpoint. All 560 red heights are read directly. Of 600 blue heights, 291 are directly visible. For every marker, assigning the other blue heights their maximum possible value of 15 gives the printed AUC. Reducing even one such height by one unit would no longer round to the printed AUC, assuming the visible readings are right. A narrower three-pixel strip lost three off-top blue readings at red crossings for NGRN, THOP1 and USP28, so it failed the monotonicity check. A nine-pixel strip confirms all the five-pixel readings after filling hidden heights. These reconstruction tests are internal arithmetic checks against manually read printed areas. They do not establish which rows generated the curves.

### Rank formulas

Arrange the heights h from smallest to largest. Each is the number of cases ranked ahead of that control, so their sum is the number of favorable pairs. To keep v controls and w of n cases, the lowest possible numerator is the sum of max(0,h − (n−w)) over the first v heights. The highest is the sum of min(w,h) over the last v. Divide by v w. The script enumerates all 91 ways of choosing 12 of the 14 controls as a second check. For person weights, assigning larger weights to worse ranks in each group can only decrease the area, and the opposite assignment maximizes it. This follows by exchanging any two weights with their other group's order fixed.

For a shared threshold, order the same controls from most to least case-like. With j starting at zero, h[j] + j observations precede control j. Counting controls whose positions fall before the pooled threshold gives the aggregate group split. When lower abundance is case-like, use the pooled count *below* the threshold as that prefix. When higher is case-like, use the count above. This assumes the cutoff is between ordered readings and ties between groups are absent.

For the area-only check, let D₁ and D₀ be the numbers above LOD among cases and controls respectively, and L₁ and L₀ the complementary counts. If cases tend to have lower readings, L₁D₀ favorable pairs are fixed by the detection split. For higher readings, D₁L₀ pairs are fixed. Add anywhere from 0 through D₁D₀ + L₁L₀ favorable pairs within the two strata. Keep splits permitting the observed area numerator. With observed steps, keep the order among above-limit readings fixed and vary only the L₁L₀ pairs entirely below the threshold. Giving those pairs half credit gives the tied-reading area.
