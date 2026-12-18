# A human muscle comparison that a simple fiber shift struggles to explain

**P61o–s · Dec 18, 2026, 18:22–18:33 UTC · AI-assisted, preliminary**  
[Start with the source audit](README.md) · [Mathematics, code and tests](bounds.md) · [Mouse histology](../junction/) · [Distinct RNA and protein questions](../aldehyde/mouse.md)

**A useful reason to measure two proteins together.** In a small human SBMA panel, normalized sarcolipin (SLN) was higher and the calcium pump SERCA1 lower. A healthy human single-fiber study found *both* more abundant in faster type IIa than in type I fibers. A simple loss of IIa in favor of I predicts the wrong direction for SLN under fixed profiles. The hard question is whether the assays, sampled tissue and reference data permit even this simple comparison.

**Revision 18 Dec 19:15 UTC.** [P62c](single/) shows that a change **within** the fast class can indeed produce both RNA directions in healthy human single-fiber profiles. The two-profile mathematics below stands. Opposite orders alone cannot exclude a mixture explanation when IIx-like and hybrid states can shift too. The new analysis gives no protein bound for SBMA.

## P61p · The comparison that changes the question

[Marchioretti et al., Fig. 8a and source sheet](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902403/) give measured SBMA/control mean ratios of 5.149 for SLN (4 and 4) and .287 for SERCA1 (5 and 4). The same people need not contribute to both. The [data check](README.md) explains why we prefer the workbook for this analysis, with a separate figure sensitivity. A common reference or a shared denominator for these two measurements is absent.

[Fajardo et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3865254/), Methods, Tables 2–3 and [Fig. 5A–B](https://doi.org/10.1371/journal.pone.0084304.g005), studied young, healthy male vastus lateralis. The quantitative blot comparison used **48 fibers from four participants**, within a five-person study. In that subset, SLN and SERCA1a per estimated fiber volume are each roughly four times higher in IIa than I. The direction agrees with the authors' text. Their qualitative result that detectable SLN tracked detectable SERCA1a is also important. Fibers share people. The nominal tests in this paper are no substitute for a donor-level analysis of older adults.

We had considered high Sln in a slower mouse muscle a reason to expect enrichment in human slow fibers. This direct comparison argues for the opposite starting assumption in humans. It does not cover all IIx, hybrid, regenerating or denervated states. Nor does a concentration per fiber volume guarantee the same order after normalization to loaded protein.

## P61r · How much can be tested without the specimen map?

Assume one measured value per person per assay, the same underlying muscle sample for each shared person, and two reported measurements that increase with one underlying tissue fraction. They can have arbitrary, very different response curves. The necessary prediction is simply that **a shared sample ranked above another on one assay cannot rank below it on the other**. This prediction also holds for any two monotone functions running in the same direction. Constant scale changes do not affect it.

* All 16 measured case–control comparisons for SLN put the SBMA value higher. Only 2 of 20 SERCA1 comparisons do.
* If both assays draw from seven controls and five patients as listed in Supplementary Table 1, the four-control sets must share at least one member. The four and five measured patients must share at least four. At least four pair comparisons must therefore agree, which is impossible with only two available. If there were six patients, as the RYR1 panel suggests, at least three would still have to agree. These assumptions need verification. The actual overlap was never supplied.
* We then let **every value** move up or down within a common factor and allowed every choice of shared subsets and every unknown pairing. The smallest factor permitting a common weak ordering is 1.824 with one control and four cases in common, 1.540 with one and three, and 2.302 with four and four. This bounds the largest individual deviation needed. It does not mean all measurements have this error.

![Tolerance needed for a common ordering](order.svg)

At 1.5-fold tolerance, at least 3/4, 2/3 and 12/16 common pair comparisons, respectively, necessarily conflict. At the smallest overlaps, losing just one shared control removes the constraint. Full overlap is a sensitivity, not a finding. If groups are unlinked, arithmetic can no longer establish that any one person has the two features.

**Attempts to break it.** Using the five plotted SLN points only as a sensitivity gives 2.303 at maximal overlap. With the two markers running in *opposite* directions, the workbook permits an exact common ordering. At maximal overlap, SERCA1 with RYR1 can be ordered with no changes and SERCA1 with PV at factor 1.016. Those were comparison checks chosen after seeing group summaries. With additive tolerances the four largest conflicts among all ten protein pairs all involve SLN. **Those are also exactly the four comparisons across loading references.** The method detects a difference. It cannot say whether this is biology, a reference effect or a mix of both.

## P61o and P61q · Two conditional scale checks

1. **Assume two fixed tissue profiles, arbitrary nonnegative marker abundance and one common scale.** At the reported mean folds, a shift in mixture alone requires at least **60.8 percentage points** between components for SLN and SERCA1, or 75.4 for SLN and calsequestrin. Giving each fold a factor of two toward one reduces the minima to 33.5 and 55.0 points. For SLN alone one expanding source would have to grow at least 5.15-fold and therefore start at no more than 19.4% of the reference mixture. This last limit applies to at least one source in a multicomponent mixture with no emergent compartment. A normally rare cell state could expand several-fold. These are thought experiments. Different tissue subsets or reference scales violate their assumptions.
2. **Assume the two young human profiles are transportable on a common measurement basis.** The central IIa/I contrasts look strikingly similar. A mixture's SLN/SERCA1 ratio must lie between its component ratios. At those central heights, including graph-reading error only, a change of mixture could move the ratio at most about 1.25-fold. The SBMA ratio of two separately normalized folds is 17.93. For four common controls and four cases the ratio of folds over all possible shared subsets is 15.59–31.22. For one and three it can be as low as 5.25. None of these is an estimate of inhibitor stoichiometry. The reference contrast has substantial biological uncertainty beyond graph reading. One very low SERCA1 component with appreciable SLN can destroy the 1.25 bound.

[Lamboley et al., Fig. 1 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC3961094/) found little or no detectable SERCA1 in the 14 type I fibers they tested, alongside 22 type II and a mixed fiber excluded from analysis. So put the most weight on the **direction test** and little on the precise two-profile ceiling. SLN relative to Ponceau S and SERCA1 relative to calnexin can move in opposite directions even with simpler underlying biology. Group-specific extraction, nonlinear exposures, age, activity, cellular composition and unmatched biopsy pieces can all contribute.

## P61s · How far does the human fiber evidence actually go?

* [Harding et al. 1982, pp. 1015–1016, Figs 5–6](https://pmc.ncbi.nlm.nih.gov/articles/PMC491638/) described ten patients before genetic confirmation was possible. Five had biopsies, one without histochemistry. There is an explicit description of type I predominance in a vastus medialis specimen and of grouped atrophic type I fibers in another specimen. The paper also describes tiny intensely oxidative fibers, hypertrophied fibers and central loss of oxidative activity. This is a direct historical precedent for the conjunction of small size and intense staining. It supplies no numerical general shift toward type I.
* [Rocchi et al. 2016, Results and Fig. 6a](https://pmc.ncbi.nlm.nih.gov/articles/PMC4911374/) cite Harding as reference 38 and present their own approximately 1.7-fold increase in the **fraction staining oxidative**. Four people with SBMA and six controls contributed 1,964 and 1,924 fibers. These counts do not measure protein mass or myosin type. Both Rocchi and Marchioretti used material from Padova, so independence is uncertain.
* [Jokela et al., Table 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4801364/) found extensive grouping of nonatrophic IIA fibers in 4 of 10 SBMA biopsies and groups of small rounded IIA/IIX fibers in 8 of 10. Six were quadriceps and four TA. The two findings can coexist. Losing IIx, expanding IIa groups and selectively shrinking fibers need not resemble a two-type replacement. [Yamada et al., Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5179045/) use two biceps samples per disease for the SBMA versus ALS immunohistochemistry. An ALS comparison does not supply a healthy control fraction.
* [Staron et al., abstract](https://pubmed.ncbi.nlm.nih.gov/10769046/) report roughly 41% type I and 31% IIA in young vastus lateralis and the largest male area contribution from IIA. [Training comparisons](https://pubmed.ncbi.nlm.nih.gov/32949027/) and [energy balance and exercise](https://pubmed.ncbi.nlm.nih.gov/31674694/), abstracts, make activity and sampling site plausible alternatives. They cannot calibrate the SBMA lanes.

## A decision for the next muscle study

Retrieve the **aggregate overlap and lane inclusion counts** first. If material exists, measure SLN, SERCA1a, SERCA2 and phospholamban in matched human quadriceps specimens on a common linear protein basis. Include both usual demographic controls and non-SBMA denervation controls. Record age, activity, section location, fiber area, myosin class including hybrids, markers of reinnervation and sample handling. Compare within fiber class using the person as the independent unit. Use a second validated protein measurement with different specificity. Check native pump function and relaxation separately from abundance. A no-change result after typing and calibration would directly weaken the intrinsic-regulation lead.

This does not nominate SLN suppression as therapy. [Fajardo et al.](https://pubmed.ncbi.nlm.nih.gov/30137316/) and [Balakrishnan et al.](https://pubmed.ncbi.nlm.nih.gov/34986021/) report different consequences of removing or reducing SLN in dystrophic mice. [Chambers et al., review](https://pubmed.ncbi.nlm.nih.gov/35044855/) already discuss opposing adaptive and maladaptive roles. Neither model settles SBMA. The [Marchioretti peer review](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM2_ESM.pdf) pp. 2 and 8 already raises a direct intervention question.

| ID | Status, confidence and current use |
|---|---|
| P61o | 4/10, conditional. High arithmetic confidence. Do not equate counts with tissue fractions. |
| P61p | 5/10, direct human comparator. Moderate for direction in the measured young fibers, low for transport. Use human fiber labels. |
| P61q | 4/10, model sensitivity. Low for the numerical ceiling in diseased tissue. Measure on a shared scale. |
| P61r | 6/10, conditional challenge. High computational confidence, low for attribution. Up to 8 if independent within-fiber data explain altered relaxation and change target selection. |
| P61s | 4/10, historical qualification. High for source content. Cite the original pathology as descriptive. |

All analyses here were developed after the SBMA group summaries were known. Direction expectations, matching and comparator tests were recorded before their respective calculations. The historical precedent was found afterward. No individual-level linkage or population inference was attempted.

**18:46 UTC follow-up.** [P61t–u](reference.md) confirm that SLN and ATP2A1 *RNA* are both enriched in healthy human fast fibers, with appreciably different magnitudes. This strengthens the direction check and further weakens numerical extrapolation of a common ratio. A relative increase can occur when both components fall.
