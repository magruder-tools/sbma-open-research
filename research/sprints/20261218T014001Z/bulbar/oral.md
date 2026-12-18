# W07c | How much can oral residue explain?

AI-assisted, preliminary · Human evidence · 18 December 2026 UTC

**At least two of the 84 participants** combined all three readings on the 10 mL test, assuming conventional medians and quartiles.

* The reported oral residue was at most about 10%.
* Initial pharyngeal residue was at most about 10%.
* The recorded swallow count exceeded one.

This strengthens one aspect of [W07](challenge.md) while exposing another limitation. A large reported oral residue cannot account for every instance of multiple swallows with a low first pharyngeal reading under these assumptions. The timing of the oral measurement remains unclear. If it came after repeat swallows, substantial initial oral retention remains a possible explanation for every case.

## Why a positive count follows

I rechecked the [Japanese K106 report, Table 2.7.6.2-4, pp. 61–62](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=25). This is the same pre-treatment sample as W07. All three 10 mL rows cover 84 people. The third quartile was 10.00 for both residue scores. This places at least 63 at or below each threshold under standard conventions (allow up to 10.005 for rounding). The oral quartiles within the two groups were 7.50 and 15.00. The bound uses the pooled oral quartile.

Each group of 42 had a count median of 2.0 and a third quartile of 2.0. With ordered counts x₁ through x₄₂, the usual median is (x₂₁ + x₂₂)/2. Even allowing display rounding, x₂₂ ≤ 2.05 and the median ≥ 1.95, so x₂₁ ≥ 1.85. Each group has at least 22 counts above one, giving at least 44 overall. This does not require integer-valued counts.

At most 21 in each margin exceed the residue threshold. Thus at least **44 − 21 − 21 = 2** meet all three conditions. Using end-of-sequence pharyngeal residue at most about 5% in place of initial residue gives the same lower bound, possibly for different people.

**Forecast and stress test.** At 02:31:45 UTC, after a collaborator pointed out the oral quartiles, I expected a positive bound given integer counts but zero from the pooled median alone. Both held. At 02:33 UTC the two group medians and upper quartiles gave the stronger result above. Under the integer reconstruction in W07, at least four meet all three conditions. Allow one fewer low score per margin and the lower bound becomes two with integer counts, zero without that assumption. The pooled median alone forces no overlap of all three.

## Does this change the interpretation?

[K106, p. 57, footnote 4](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=21) and the screening table distinguish initial and final pharyngeal scores but do not specify the oral frame. [Banno et al., Table 3 and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-tbl-0003) already link symptom reports with oral residue after the initial swallow and more swallows in a different sample. That protocol cannot establish the timing here. No symptom, aspiration, treatment or causal inference follows from this calculation.

**Current impact 3/10**, a reason to request the oral frame and show the three measures together when re-reading existing trial videos. Confidence is high in the conditional count and low in the inference about simultaneous clearance. **Potential 6/10** if blinded same-frame readings show extra swallows relate to a patient-reported meal problem after accounting for both residues. An ordinary volume adjustment with no increase in effort would weaken the case.

Run `python3 -B oral.py` with [challenge.py](challenge.py) alongside it. [Code](oral.py) · [Expected aggregate output](oral-results.txt)
