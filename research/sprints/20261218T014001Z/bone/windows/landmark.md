# What changes if the clock starts at weakness or stops at 80?

**B10d–e · 18 December 2026, 07:52–07:57 UTC · AI-assisted, post hoc.** Further checks of [Kawase et al., Figure 3, p. 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/PMC12676183.1.pdf#page=9). [Which time window?](README.md) · [Feasibility methods](logrank.md)

## B10d · Start after the onset of weakness

The cumulative curve in panel B includes first fractures **before** weakness. Restricting attention to people still free of a first fracture just after the onset-year step gives a curve value of about **11% by year 10**, compared with about 20% when earlier events are included. The summary “10 years” describes timing in the subset who fractured. It does not mean that half of all patients fracture by year 10.

For cumulative curve F, the conditional value through t starting immediately after the step at zero is **[F(t) − F(0)] / [1 − F(0)]**. This is a property of the displayed Kaplan–Meier estimate. A sample recruited around a mean age of 54, with earlier events collected by interview, cannot directly supply a prospective probability from weakness onset.

| Which steps are included? | Through just before year 10 | Through the year 10 step | Through year 20 |
|---|---:|---:|---:|
| Start before the zero step | 7.4% | 12.0% | 38.2% |
| Start after the zero step | 6.4% | 11.0% | 37.5% |

The jump around year 10 matters. The main re-expression uses 0.19921 and 0.09975. Allow ±.003 plotting error at both readings and the result ranges from 10.4% to 11.7%. These are graphical sensitivities only. The number at risk falls to 24 by year 20 and six by year 30.

**An additional denominator check.** The onset panel has 99 at risk at zero and no visible censor marks at earlier times. A starting count of 109 implies 10 earlier first events, 9.17%, close to the curve just before zero, 9.05%. Starting at 108 implies 9/108, 8.33%. The difference matters because Table 1 and [Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx) have 108 durations and [different implied means](../tables/README.md). Onset might have become known later. Different eligible sets, rounding or different definitions of duration are also possible.

Using 109 people and 42 first events, both axis calibrations admit integer aggregate risk tables within .003 vertically. Under those conditions and grouped integer times, both panels first reach **21 of 42 observed events** at the reported case medians of 51 years of age and 10 years from onset. They reach 22 a year later on each scale. Averaging the two middle grouped times gives an extra half year. A lower median convention, finer unplotted times or reporting precision could account for this. With all ticks, even 41 events fit panel B at .003. An initial 108 fits only at .008 or higher among tested tolerances. The graph cannot identify the exact analysis set.

**Impact 5/10** for designing an inception cohort and specifying integer-year endpoints. Confidence is high in the conditional calculation, moderate in its count assumptions and low for clinical forecasting. Potential 6/10 with verified time origins and prospective replication. The 11% was anticipated after inspecting the curve and before formal landmark and count checks.

## B10e · Stop at age 80

**The last event moves the reported log-rank comparison across .05 under the standard grouped test.** A late event can matter in a small risk set. The earlier difference between groups remains visible.

Figure 3A shows three patients and one control at risk at 80, then a censor mark in the SBMA group before its last jump. A further censor mark lies on the jump. With events preceding censoring at a tie, that leaves two patients and one control at risk and one event in SBMA. The last control’s horizontal mark and line end are to the right of the final step. Its vertical tick is offset but still at or after the last step on the grouped age scale. With earlier withdrawal of that control, a different rule for ties, weights or unplotted times, reassess the calculation.

For a two-sided **p reported as .044** and a positive log-rank score U for more events in SBMA, put z = U/√V. In the final risk set the control event count has expectation 1/3 and variance 2/9. Removing that contribution gives

**z through 80 = (z√V − 1/3) / √(V − 2/9).**

One can bound the sensitivity without reconstructing the intervening risk sets.

* **Upper bound.** Each event contributes at most 1/4 to the standard hypergeometric variance, allowing the usual reduction for ties. Thus V ≤ 45/4.
* **Lower bound.** The table falls from 109 and 21 to 105 and 20 before age 20. There are five event steps and no visible censor marks in this span. For these events the smaller group fraction is at least 20/129, so its product with its complement is at least 20×109/129². The correction for grouped events is at least 120/124. Including the last step, V ≥ 5 × (20×109/129²) × (120/124) + 2/9 = 0.8561.
* **Result.** Use both endpoints of the rounding interval [.0435, .0445], both extremes of V and the internal stationary point √V = 2z/3 when inside. The age-80 p-value is confined to **.05253–.06000**. The tighter [graph-based variance bounds](logrank.md) at .002 give **.05451–.05604**. The example yielding .04394 gives .05518 through 80. No other step occurs after 70.

These are bounds conditional on the published result and test convention. We chose this cutoff after seeing the sparse tail and predicted a crossing before doing the calculation. There is no justification here for preferring an age-80 test or treating a value just above .05 as evidence against an association.

### How far apart are the curves earlier?

Integrate each displayed first-fracture-free curve over the same ages. Starting at age 40, divide each curve by its own value after 40 to restrict the comparison to those still event-free. These are areas in years under selected historical curves. They do not measure years of disability or time lost through an intervention.

| Through age | SBMA vs control cumulative estimate from birth | Difference in restricted fracture-free years from birth | Difference starting at 40 |
|---|---:|---:|---:|
| 60 | 31.1% vs 18.1% | −2.48 | −1.38 |
| 65 | 41.9% vs 18.1% | −3.29 | −2.02 |
| 70 | 53.0% vs 18.1% | −4.76 | −3.41 |

Curves use integer age steps, fitted with all ticks. Using unrounded horizontal positions changes the area differences by about .01 year or less. Cumulative estimates at a jump depend on which side of it is read. Only three controls have events over the entire curve. Sampling uncertainty, differential recall and censoring could outweigh the graphical precision.

**Impact 5/10** for reviewers deciding how much weight to give a borderline age comparison. High conditional confidence in the calculation. Low confidence in absolute population estimates. Potential 6/10 with a confirmed final risk row and log-rank components. A more valuable follow-up would measure first and repeat fractures from study entry in concurrent groups, with mobility time and explicit handling of death and loss to follow-up.

## Reproduction

Run `python -B onset.py` and `python -B tail.py` with the [same inputs](README.md#reproduction). Panel B uses vertical strokes of crosses, since adjacent horizontal strokes can merge. The count ranges are outer bounds from the aggregate graph, checked for feasibility by backwards survival intervals. A singleton on a feasible graph fixes that aggregate count under those assumptions. The late-event calculation is checked by numerical optimization and by direct truncation of example paths. Areas use both exact step summation and numerical integration.

[Landmark code](onset.py) · [Conditional values](results/conditional.csv) · [Age constraints](results/age.csv) · [Onset constraints](results/onset.csv) · [Late step and area code](tail.py) · [Bounds](results/tail.csv) · [All cutoff examples](results/truncated_examples.csv) · [Areas](results/restricted_area.csv)
