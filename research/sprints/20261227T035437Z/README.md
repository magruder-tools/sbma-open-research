# SBMA research checkpoint · 27–28 December 2026

**Start with the [two-minute brief](brief.md).** This research session is closed. The work uses public data on spinal and bulbar muscular atrophy (SBMA, Kennedy’s disease) and related models. It is exploratory, AI-assisted and open for independent checking. It does not establish a treatment benefit or a validated biomarker.

## Choose a question

| Question | Where to start | What to keep in mind |
|---|---|---|
| How much does the choice of control change apparent RNA recovery? | [Human muscle cultures](lines/) · [Methods](lines/methods.md) | Two lines per group. The exposed controls also changed. |
| Could a muscle signal help distinguish SBMA from other causes? | [Mouse treatment](reversal/) · [External comparisons](reversal/external.md) · [Further controls](reversal/holdout.md) | Age, denervation and another disease model can reproduce parts or all of the signature. |
| Does a biopsy response track function? | [AJ201 evidence](biopsy/) · [All feasible pairings by outcome](biopsy/results/pairs.csv) | The sponsor’s aggregate margins permit different individual-level relationships. |
| Does a higher receptor ratio imply more short protein? | [AR-A](short/) · [Figure check](short/methods.md) | Consider a falling denominator, processing, the antibody and the plotted sample count. |
| How sensitive is the nerve result to age? | [Human nerve conduction](nerve/) | Age at diagnosis is a proxy for age at testing. |
| Can an outside cell line be identified? | [Mouse data provenance](lineage/) | Shared sequence evidence is too sparse for attribution. |

## Status and checks

* [Initial questions](questions.md) and [reviewer calibration](quality/) preserve predictions and corrections. Within each section, dated plans distinguish forecasts from checks made after seeing the results.
* [Muscle AR controls](reversal/ar-plan.md) and [motor-neuron enrichment](peptides/plan.md) remain open. There are no new results for those plans in this checkpoint.
* Run `python3 check_brief.py` from this directory with standard Python 3.12 to test the brief against the saved tables. Each section supplies its own sources and deeper reproduction steps. Raw datasets are not bundled.
* [Previous brief](../20261218T014001Z/brief.md) · [Previous sprint](../20261218T014001Z/) · [Research library and corrections](../../README.md) · [Repository](../../../README.md)

This dated branch preserves the earlier work. No change to the main branch or outreach is implied.
