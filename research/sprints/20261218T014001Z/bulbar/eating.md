# W13e–h, W13r | What does a count of swallows add?

AI-assisted, preliminary · 18 December 2026 UTC · **Cross-sectional sample bounds**

[Banno et al., Tables 1–4, Methods and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-tbl-0003) reported that the 53 men with a lower ALSFRS-R swallowing score averaged 1.7 swallowing sessions, compared with 1.2 in 58 men scoring four. The number C is from the first small 3 mL barium administration. The authors already emphasized this difference. My question was whether C could be redundant once the amount remaining in the throat after the first swallow (F) is known.

## Two kinds of information in the same film

Under the printed means and SDs, C explains **at least another 3.57%** of the sample variance in the binary eating indicator beyond a linear fit to F alone. This leaves a positive partial correlation of at least .191. The guarantee also holds separately beyond age or the penetration–aspiration scale, with smaller bounds. It does **not** follow beyond the amount left in the mouth or beyond F and age together.

The calculation uses the correlation of each measure with group membership from the difference in group means and pooled within- and between-group sums of squares. Allowing all means and sample SDs to vary ±0.05, the minimum correlation for C is .25894 and the maximum for F is .17706. In a linear model containing both, R² must be at least that for C alone. Subtract the maximum R² for F to get the stated increment. The partial correlation has positive sign and magnitude at least √[(.25894²−.17706²)/(1−.17706²)]. No Gaussian assumption is needed for this sample identity. The unknown relation of F with age matters. For example, assuming a correlation of .25 leaves no guaranteed increment above both. Age bands in the likely overlapping [Hashizume study, Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5742386/#g003) cannot supply the individual correlation reliably.

## Would it help just to mark whether C exceeds one?

I enumerated aggregate histograms consistent with both groups' and the combined sample's rounded means, SDs and extrema. Whole counts are plausible. Half counts allow for possible averaging by two readers. Neither rule was verified. The [qualitative Q label in Figure 1](patterns.md) concerns the two-administration protocol.

| Possible percentage with C above one | Lower item | Full item | Controls | Lower minus full, points |
|---|---:|---:|---:|---:|
| Whole counts | 45–58 | 9–17 | 15–25 | +28 to +50 |
| Half counts permitted | 42–98 | 9–33 | 15–36 | +12 to +89 |

At either precision, the lower-item group is above controls. The full-item group need not be. The numerical and qualitative percentages differ. This is expected if the second administration adds information or the grading rules differ. A pooled equal-variance two-sided t test cannot reproduce both Table 3 P=.001 and Table 2 P<.001 under either grid. With unequal variances, both are feasible. The paper names Student's t test without enough implementation detail here to conclude there was an error. I used no P values to narrow the main ranges.

The direction of the whole-count rate gap survives removing any ten people. It need not survive removing twenty. The 20-person [repeat study](count.md) recruited at the same center during part of the original study's calendar window. Its independence is unknown.

## A low count cannot clear the airway

Table 4 gives 19 penetration labels among 58 men with a full eating item. The mean C in those 58 is at most 1.25 under rounding, with minimum 1. Thus at most 14 of 58 have C ≥ 2. At least five labels must occur in people with C below two. With the observed range 1–4 and SD at least .55, **at least seven** must. For z=C−1 between 0 and 3, the indicator of z≥1 is bounded above by (4z−z²)/3. Summing gives an upper bound of 12.3775 on the integer number with C≥2.

If C is an integer, the histogram bound strengthens to **at least nine** labels among men scoring four and swallowing once in the first administration. Even requiring initial F below 50% leaves unavoidable overlap under that assumption. With eight or more high F scores and one at least 74.5%, the smallest sum of squares consistent with the mean would exceed the largest allowed by the SD. Without the integer assumption the latter overlap is unresolved. The qualitative Q count of 17 in this group also cannot cover all 19 penetration labels.

These are bounds on **people examined**, with uncertain alignment across administrations. There is no proof of airway entry during the specific swallow counted, of aspiration, or of an association with future illness. See [the source ambiguities](patterns.md) before using airway labels. Patterns could reflect adaptation, severity, or which administration was selected.

**Impact 5/10, potential 6/10.** High confidence conditional on the printed margins, lower confidence in the grids. Studies should preserve both how much is left and how many swallows occurred. A useful test would add time and effort during meals and compare their changes with blinded, separately dated film measures. Prediction of change beyond age, baseline function, and oral and pharyngeal residue would increase confidence.

**Chronology.** December 18 UTC, 04:02:41–04:07:18, after seeing the means. I forecast an incremental count signal, a whole-count gap over 20 points and no clear full-item excess vs controls. These held. I expected the gap to survive arbitrary removal of 20 and no forced overlap with F<50. Neither expectation held under whole counts. At 04:26:13, before jointly imposing both P labels, I expected pooled t tests to struggle and unequal variances to help. This check is exploratory.

Run `python3 -B eating.py` using Python 3.10+ standard library, optionally `python3 -B eating_check.py` with SciPy for t tests.

[Code](eating.py) · [Expected output](eating-results.txt) · [Test compatibility](eating_check.py) · [Expected output](eating_check-results.txt)
