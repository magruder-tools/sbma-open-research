# When did the fractures happen?

**B10a–b · 18 December 2026, 07:44–07:48 UTC · AI-assisted and preliminary.** Reanalysis of published aggregates from one Japanese cohort, [Kawase et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/). The same participants underlie [B08b](../README.md) and [B08c/j–l](../tables/). The separate [Japanese trial safety analyses](../../fractures/) use different reports. No assumption of independence between Japanese studies is made.

**The 39% figure includes events before study entry under the best-supported reading.** During the study, 25% of participants with SBMA reported fractures. The often quoted ten years from weakness refers to people observed to fracture. The published curve shows about one in five at that time. These distinctions matter for explaining risk and for selecting a trial population.

## B10a · A cross-tabulation hiding in three totals

An earlier project review distinguished the reported counts but left their reconciliation open. The paper uses similar language for two different intervals, even within one Results paragraph. The locators below are in the [journal PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/PMC12676183.1.pdf) and [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx). Both were inspected.

| Window | SBMA, people with ≥1 | Controls, people with ≥1 | Two-sided Fisher p | Source |
|---|---:|---:|---:|---|
| History at entry | 20/109 | 1/21 | .194 | p. 5, Table 2 |
| Baseline to study end | 27/109 | 2/21 | .159 | pp. 6–7, Table S4 and its footnote |
| Ever through study end, inferred definition | 42/109 | 3/21 | .0438 | p. 7, Figure 3A and Discussion p. 9 |
| First during observation, among those without a history, inferred | 22/89 | 2/20 | .233 | Subtraction |

Table 2 counts **29 fractures** in SBMA and Table S4 counts **38**. Their sum of **67** equals the Discussion’s 3 major plus 64 other fragility fractures from birth through the end of observation. Figure 3A starts at birth with 109 and 21 at risk. This supports the third row. The 38 is numerically equal to the number of fracture-coded events inferred in [07OP](../../fractures/period.md), an entirely different observation. Do not pool them.

If the populations and definitions align, **20 + 27 − 42 = 5** people with SBMA contributed to both windows. In controls **1 + 2 − 3 = 0**. Within SBMA the implied table is

| History at baseline | During follow-up | None reported during follow-up | Proportion reporting a fracture |
|---|---:|---:|---:|
| Yes | 5 | 15 | 25.0% |
| No | 22 | 67 | 24.7% |

The crude odds ratio is **1.02** with an equal-tailed conditional 95% interval **0.26–3.39**. The ratio of observed proportions is 1.01. A previous fracture would identify only 5 of 27 later reporters. **The estimate does not establish equivalence.** Changing overlap by one person while keeping the first two totals fixed gives an odds ratio of 0.72 or 1.39. People could be particularly prone to *multiple* fractures. Even under the main interpretation, allocating the 11 additional reports beyond one per person in either direction permits a ratio of fracture counts per participant of **0.67–3.24** for history vs none.

The study used interviews in person and by phone (p. 2). S4 gives mean observation periods 6.55 and 7.3 years by disease group. Exposure time by prior fracture, missing follow-up and mobility after injury remain unknown. The annual DXA analysis excluded some participants and measurements. That rule need not apply to interview follow-up. Baseline selection included restrictions on existing therapies and implanted metal plates. The cross-tabulation would fail if 42 is based on a different outcome, interval or subset. It also cannot test the prospective role of [baseline T-score in S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx).

**Impact 5/10.** Before using prior fracture alone to enrich a study for events, verify the four cells, person-time and repeat-event counts. High confidence in the arithmetic, moderate in the overlap, low in prediction. Potential 7/10 if confirmed in prospective studies and if a more useful selection criterion emerges. The proposed overlap was identified after seeing the three marginal totals, before checking the birth-to-end sum and Figure 3 risk tables.

## B10b · Which median?

The abstract and graphical summary highlight a first fracture 10 years after weakness. The Results on p. 7 restrict the timing summary to patients with observed fractures. A median **among observed cases** can be much earlier than the time when a cumulative curve passes one half.

| Figure 3 scale | Highlighted time | Curve immediately before and after the step | Approximate year crossing 25% | Approximate year crossing 50% |
|---|---:|---:|---:|---:|
| A · age | 51 | 19.3–20.2% | 56 | 68 |
| B · from weakness | +10 | 15.8–19.9% | +13 | +24 |

These ranges bracket graphical steps. They are **not confidence intervals**. Panel B extends before weakness, reaching about 9–10% at time zero. Neither panel is a prospective survival curve from the date of enrollment. Panel B lists 99 at risk at onset, 80 at year 10, 24 at year 20 and six at year 30. Enrollment required survival to assessment and earlier events were ascertained retrospectively. Recall, selection and censoring can materially affect the curves. Their later crossings are descriptive only.

**Impact 5/10.** For trial planners and clinical writers, specify whether the question is about a typical observed case, a new event after entry or a curve beginning before recruitment. High confidence in the plotted distinction. Low confidence in transporting absolute times to an individual. Potential 6/10 with prospective calibration from a defined starting point. After inspecting a preview of Figure 3, we predicted a value below 25% at +10 and a half-crossing later than +20, before measuring the vector paths.

## Reproduction

Run `python -B windows.py` and `python -B curves.py` from this directory. For the latter, optionally append a local path to the cited PDF. Tested with Python 3.12, SciPy 1.17, NumPy 2.5.5, requests 2.34.2 and PyMuPDF 2.2. Source size and layout can vary by publisher copy. The code checks the PDF digest.

- [Person counts](windows.py) · [Windows](results/windows.csv) · [All overlaps](results/overlap_sensitivity.csv) · [Additional counts](results/counts.csv). Exact two-sided Fisher probabilities sum all tables with probability no greater than observed, checked by integer arithmetic. Equal-tailed odds-ratio limits use a different tail convention. No independence between windows is assumed. These contingency tests do not use event times and cannot verify a log-rank calculation.
- [Curve geometry](curves.py) · [Landmarks](results/landmarks.csv) · [Crossings](results/crossings.csv). Read vector paths from p. 9. Fit linear calibrations using all tick marks or only the endpoints. Read the steps a quarter and half a year on each side of each landmark. Both calibrations give the same crossing years to the nearest year. No participant data or source artwork are distributed.

[Does the log-rank result fit the graph?](logrank.md)

[Conditioning on onset and checking the last event](landmark.md)
