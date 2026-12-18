# Two tests round to .044. Could the survival test really have done so?

**B10c · 18 December 2026, 07:46–07:53 UTC · AI-assisted aggregate feasibility check.** Related [window definitions and curve timing](README.md). **Impact 4/10.** Reviewers can retain the reported test as plausible. Confidence is high in mathematical compatibility under the stated assumptions and low in identifying the study’s precise calculation. A directly tabulated observed-minus-expected score and variance would resolve this without sharing patient records. Potential 5/10 for fixing the precision of evidence summaries.

[Kawase et al., p. 7 and Figure 3A p. 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/PMC12676183.1.pdf#page=9) give 42 of 109 people with SBMA and three of 21 controls, and a log-rank p-value of .044. Ignoring time entirely, Fisher’s two-sided exact test on those totals gives **.043757**. We noticed this coincidence after looking at the paper and then predicted the plotted time information would permit .044 or lack sufficient precision to rule it out.

**The log-rank result is compatible with the graph.** Visible censor crosses can represent several people at the same age. Different allocations across those ages can put the test on either side of .05, including at the printed value. There is no basis here to infer that the authors substituted tests.

## How closely can the graph be matched?

The entries are constructed examples consistent with the specified constraints. None is an estimate of the probability that the true test gave a particular result.

| Maximum absolute plotting error allowed | Check censor heights as well as ages? | Example close to .044 | Higher example |
|---:|:---:|---:|---:|
| .0020 | No | .043969 | .051733 |
| .0020 | Yes | .043935 | .052285 |
| .0012 | Yes | .043675 | .051368 |

The first row uses the initial tolerance. The later constraints came after inspecting the PDF geometry. The table fits both axes using all ticks. A sensitivity using only end ticks admits examples at .002 but fails the tightest .0012 criterion with censor heights enforced. A failure at a fraction of a plotting unit can result from rounding of the graphic itself. The .002 tolerance corresponds to about 0.27 PDF points on the vertical axis. It is a graphical sensitivity choice, not a known measurement error distribution.

## Feasibility calculation

[Code](risk_graph.py) · [Outer bounds and failures](results/logrank_bounds.csv) · [Admissible examples](results/logrank_examples.csv). Run `python -B risk_graph.py` as for [the curve script](README.md#reproduction). No individual records are required or produced.

1. Read only the two cumulative step functions, age ticks and censor marks in panel A. All step positions and horizontal censor centers are close to integer ages. Require ≥1 event per step, ≥1 censor per visible censor age and none elsewhere. Require the reported totals and the numbers at risk just before ages 0, 20, 40, 60, 80. The last control cross has an offset vertical stroke. Using that stroke instead of its horizontal center moves the end by one rounded year and leaves the last control in the risk set either way with events first.
2. For an aggregate risk set r with d events, new survival is previous survival × (r−d)/r. Apply censoring after any same-age events. If checking symbol heights, the plotted cross at ties is modeled as the midpoint of the vertical step. All times and symbol locations are read from the PDF. Overplotted symbols can hide multiplicity. Unmarked censor ages or finer event times would change the constraints.
3. For each age maintain possible remaining and cumulative event counts. Forward propagation uses an interval hull of feasible survival values, so the score bounds can be loose. A backwards pass inverts each step and retains the union of allowable intervals. Check every constructed aggregate path directly against totals, the risk table and plotting tolerances. Four deterministic choices and 500 seeded draws among compatible transitions are tried per example setting. Entries shown were deliberately selected to test existence. Neither the draws nor the extremes describe the sampling distribution.
4. Use the standard unweighted log-rank numerator U, expected minus observed events in controls, and hypergeometric variance V. For d total events with r and s at risk in the two groups, N = r + s, add d r s (N − d) / [N²(N − 1)] to V when N > 1. Compute the two-sided normal reference at U/√V. Independently sum the discrete hypergeometric moments using the other group. The .043935 example has U = 5.17386 and V = 6.59485.

Approximate **outer** p-value limits at .002 with all ticks and marker heights are .0281 and .0674. These combine separately bounded score and variance and can include unattainable combinations. The explicit examples already establish the ambiguity of inferring significance from a graph. Nothing here challenges the direction of the plotted comparison or provides a prospective effect estimate.
