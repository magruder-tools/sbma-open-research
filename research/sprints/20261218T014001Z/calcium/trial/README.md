# Two mouse treatments shift the fiber size distribution. Grip tells a different story.

**P63a,e,f · 18 December 2026, 19:06–19:27 UTC · AI-assisted, preliminary**  
[Original paper, Fig. 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC13031173/#f5) · [Separate concern in Fig. 5D](display.md) · [Human muscle question](../single/) · [Reanalysis](trajectory.py)

**Decision.** If repeating a SERCA activation study in SBMA, prespecify a measure of specific force or relaxation and obtain evidence of pump activity in the treated animals. A larger share of large fibers alone would be ambiguous. In the displayed results, **both** compounds shift the size distribution in the same direction across a wide range of cutoffs. Only the SERCA activator shows a consistent advantage in normalized grip in the last four displayed weeks.

![Differences from vehicle in baseline-normalized grip and in the cumulative proportion of fibers above nine thresholds](shift.svg)

## What the study actually compared

[Gromova et al. (2025)](https://doi.org/10.1093/hmg/ddaf074), Results under “Pharmacological modulation”, Fig. 5 on p. 1245 and Animal studies on p. 1248. Male BAC fxAR121 mice received the SERCA activator CDN1163, the fast muscle troponin activator reldesemtiv or vehicle. The paper reports six animals per group, at least three litters, and random assignment **by cage**. Results and Methods place enrollment at or around 14 weeks, with a 12-week intervention. The caption places baseline at 16 weeks immediately before enrollment. Nine post-baseline weeks are displayed. We cannot resolve whether first dosing preceded baseline or how ages, visits and treatment aligned. We did not find a statement of blinding, a cage count or a per-week denominator in the main report.

The figure marks a grip difference at week 24, a higher fraction of fibers above 2,400 µm² with CDN1163, and a difference in the 800–1,000 bin for reldesemtiv. The paper already describes the rescue as modest. Its Discussion suggests a late functional improvement, while Results says neither compound altered the trajectory of atrophy. Our comparison asks what can be learned from the **other weeks and all ten bins together**. We developed it after seeing the figure and recorded the expected directions before digitizing.

## P63a · How much apparent functional improvement?

The chart subtracts vehicle at each age. The scale is percentage points of each group's baseline-normalized grip. For example, moving from .777 to .905 gives +12.8 points.

| Displayed interval or week | CDN1163 minus vehicle | Reldesemtiv minus vehicle |
|---|---:|---:|
| Weeks 17–20, mean | +3.3 | +0.2 |
| Week 19 | +13.6 | +2.2 |
| Week 24 | +12.8 | −1.5 |
| Week 25 | +7.8 | −5.2 |
| Weeks 22–25, mean | +8.9 | −2.9 |
| All nine weeks, mean | +6.0 | −0.5 |

Every plotted group mean remains below 1.0. The signal is **relative preservation compared with vehicle**. Omitting any one displayed week gives averages of +5.0 to +7.0 points for CDN1163. Allowing each marker center to vary independently by two pixels, four where especially obscured, gives +5.2 to +6.7 points over nine weeks. For reldesemtiv the corresponding reading range spans zero (−1.4 to +.5). These are sensitivities of plotted summaries, not confidence intervals. They cannot address attrition or correlation over time.

**Why the asterisk can appear only at week 24.** The raw estimated gap at week 19 is slightly larger. A common error term with the same sample size and comparison procedure at every week would rank larger gaps first. However the printed error bars differ. If each bar represents an independent arm mean ± SEM, combining the two SEMs in quadrature gives gap/SE ≈2.54 at week 19, 3.35 at week 24 and 1.00 at week 25. This could readily change the order. We cannot recover the exact analysis from the caption's two-way ANOVA and Dunnett comparisons. No significance claim follows from these ratios. A difference in which visits carry a star cannot establish a late onset of action.

**Why raw grip and cage counts matter.** To illustrate normalization, suppose all mice in each arm have a common arm-specific baseline. A baseline in the CDN1163 arm just 6.7% below that of vehicle would make the two absolute means across the nine plotted weeks equal. This is a hypothetical calculation from .833/.893, with no evidence that such an imbalance occurred. With varying baselines one also needs their covariance with normalized change.

For a conditional, symmetric two-sided randomization test of one drug versus vehicle, hold the third group fixed and assume k exchangeable cages per arm, no blocking. With three cages each, only 20 allocations are possible and the minimum two-sided P is .10. With four each it is 2/70 ≈ .029. This is a resolution limit for that particular test. We do not know k, the allocation restrictions or what correlation existed within cages. It cannot be applied to refute the reported model. Litter counts do not resolve it.

## P63e · What changes beyond the largest bin?

Panel C samples an outer gastrocnemius region described as type IIb. These ten percentages sum to approximately 100% per group. We normalized the small reading discrepancies and assigned increasing scores 0 to 9 from the smallest to the largest bin. Mean scores were **5.08, 5.65 and 5.51** for vehicle, CDN1163 and reldesemtiv, respectively. The difference in score equals the sum of the differences in the fractions above each of the nine boundaries.

| Difference from vehicle | CDN1163 | Reldesemtiv |
|---|---:|---:|
| Fraction above the 1,800 µm² boundary, percentage points | +13.6 | +11.0 |
| Above 2,400 µm², percentage points | +3.7 | +2.5 |
| Mean bin shift | +.58 | +.44 |
| Mean shift allowing four pixels of error in every bar | +.38 to +.77 | +.25 to +.63 |

The **seven** cumulative differences from 1,200 through 2,400 µm² stay positive for both drugs under this last reading scenario. The first two boundaries are less certain. These are overlapping cuts of the same size distribution. They cannot be treated as seven replications or used to recover animal-level precision. The point separation is largest around 1,800 µm², chosen after inspection.

* **Significance remains unknown.** Because proportions sum to one, the standard error of a mean score with weights w is bounded above by the smallest sum of |wᵢ − c| × SEMᵢ over constants c. Applying that triangle inequality to the approximate printed SEMs gives upper SEs for the differences near .28 and .35 bin, conditional on independent arm means and those marginal SEMs. The actual covariance, cage effects and exact raw heights are unknown.
* **A shift in bins does not identify mean area.** Even if the tails were restricted to 600–800 and 2,400–2,600 µm², concentrating treated fibers just inside the lower edge of every bin and vehicle fibers at the upper edge could give a *lower* mean area for CDN1163 by about 84 µm². The reverse arrangement could give a higher mean by 316. Nor does the sampled outer region determine muscle mass. Fewer small profiles, changing counts, sampling location, section angle and true growth all merit consideration.
* **Exploratory scale check.** Assuming uniform positions within bins, treated/vehicle ratios of the quartiles are 1.079, 1.067 and 1.069 for CDN1163 and 1.053, 1.052 and 1.050 for reldesemtiv. A near-common scale change is compatible with both. The grip and histology summaries are for different measures and anatomical contexts. They cannot show that within a mouse one change mediates the other.

## P63f · Can the example images resolve the ambiguity?

No. For a circular cylinder, an oblique section at about 18–21° instead of perpendicular can increase its area by about 5–7% while leaving its minimum width unchanged. This is just geometry. We asked whether the printed examples favored this simple explanation.

The three 100 µm bars in Fig. 5B measure 78, 78 and 79 pixels. Broken boundaries make direct segmentation unreliable. The initial cutoff retained **zero**, three and **zero** complete eligible objects. We varied intensity, pixel connectivity, cropping, opening or closing of narrow bridges, area screens and the scale calibration. Only 136 of 864 related choices left at least eight objects per field. Every such choice involved morphological processing. In this subset the mean minimum caliper width for the CDN1163 field is consistently higher than vehicle, and elongation is lower. This weighs against greater obliquity as the sole explanation *for that example*. Only 70 of 136 choices give a higher share above 2,400 for CDN1163, 44 for reldesemtiv. Printed fields cannot substitute for the masks or estimate a drug effect.

**Next check.** Obtain the cage assignment, baseline and dated absolute grips, exclusions, and blinded animal-level size distributions with sampled area, count, minimum caliper and section orientation. Test a prespecified trajectory contrast and a single distribution summary. Keep whole-muscle mass, specific force, calcium uptake, relaxation and any molecular readouts distinct. The untreated calcium images in Fig. 4 and the [two ambiguous RNA displays](display.md) cannot verify target engagement under treatment.

| Finding | Current impact | Confidence and use |
|---|---:|---|
| P63a | 5/10 | High for direction in the display. Low for a treatment estimate. Require actual trajectories and randomization units before using this result for planning. |
| P63e | 5/10 | Moderate to high for the binned pattern. Low for a biological difference. Potential 7 if a replicated, blinded study separates size and specific force with pump engagement. |
| P63f | 3/10 | High that the displayed examples are insufficient for a group estimate. Very low for the biological meaning of the segmented shapes. Obtain original masks. |

## Reproduce

Run in this folder with Python 3.12, PyMuPDF, requests, NumPy, SciPy, pandas and Pillow. [Source acquisition](compare.py) checks the exact published figure. The [trajectory script](trajectory.py) includes the approximate read coordinates, a separate automated strip and marker check, error scenarios and constrained linear programs. The automated readings give +.59 and +.44 bins, with week 19, 24 and 25 grip differences of +13.5, +12.7 and +7.8 points for CDN1163. [The field test](fields.py) measures convex-hull calipers on unit pixels and ellipse aspect by second moments in the original graphic. These procedures differ from MyoSoft on original histology. All reanalyses are post hoc. No original graphic or raw measurement record is reproduced.

```sh
python -B compare.py inputs --fetch
python -B trajectory.py inputs
python -B fields.py inputs
python -B chart.py shift.svg
```
