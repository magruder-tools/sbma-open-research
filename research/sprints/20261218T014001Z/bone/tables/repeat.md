# What would have to drive the repeat-length correlation with fractures?

**B08j · 18 December 2026, 07:22–07:26 UTC · AI-assisted aggregate reanalysis.** A conditional constraint, with no independent replication.

**Counting fractures and counting people lead to different questions.** In [Kawase et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/), [Supplementary Table 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx) reports a Pearson correlation of **0.194** between CAG repeat size and number of fragility fractures in 104 people. If that count is for the baseline history, the additional reports beyond the first have to be weighted toward longer repeat lengths. A binary history indicator would yield a substantially smaller correlation. This does not establish a mechanism, individual susceptibility or risk of a future fracture.

## Which events are in the count?

* **Baseline.** Table 2 gives 29 fractures among 20 of 109 people. Supplementary Table 2 gives CAG results among 18 with and 86 without a history, 49.5 ± 3.2 vs 48.0 ± 4.3. Table 1 gives 48.2 ± 4.2 in 104 overall.
* **Subsequent observation.** Supplementary Table 4 gives 38 events among 27 of 109. The text also gives 42 people in the first-event analysis. These totals cannot be substituted for one another. The Results prose accompanying Table S3 refers to incidence, while its actual row is labeled number of fragility fractures. The Methods describe interviews covering number, site and cause.
* **Inference boundary.** The Table S3 row is near the baseline results but lacks an explicit time window. The calculations below require the baseline interpretation and a common set of 104. If it refers to another interval or another definition, discard the recurrence inference. Multiple fractures could occur in a single accident.

## Aggregate constraint

Let X be CAG length, B any history and Z the number of fractures beyond the first per person, zero for those without one. Let e be the total of Z. Among CAG-measured participants there are 18 positive histories. Because two further positive histories lack CAG, **0 ≤ e ≤ 9**. Let S be the sum of squared deviations of X and μ its mean.

If the count were binary, the subgroup summaries give **r = 0.137–0.142** after allowing integer repeat lengths, rounding and sample SDs. That excludes 0.194. For e > 0, the centered sum of squares of the count Y = B + Z is

**V = 18 + 2e + Σ Z² − (18 + e)²/104.**

The cross-product from first reports is **F = 18 × (mean X among positive histories − μ)**. The mean repeat length weighted by additional reports alone must then be **μ + (r√(SV) − F) / e**. These are algebraic constraints on event weighting. They assign no repeat length to anyone.

* With continuous lengths and rounding allowed, μ ≥ 48.15, F ≤ 18 × 1.40, S ≥ 103 × 4.15² and Σ Z² ≥ e. Taking r ≥ 0.1935 and the least favorable bound over e = 1 to 9 gives **at least 50.93 repeats** for the additional contributions.
* Treating the reported repeat lengths as integers and enforcing sample means and SDs tightens the necessary lower bound to **51.33**. The additional reports contribute at least **34% of the centered cross-product** under those assumptions. The calculation allows the count to be concentrated in a few people and does not establish that every compatible moment combination can be realized.
* This pattern was predicted at 07:22 after seeing the correlation and subgroup summaries, before extracting the 29 baseline reports. The forecast was a lower bound above 50 or incompatibility. A narrow set of high-count histories could drive the finding. An analysis of time to first fracture could give a different result.

[Binary constraints](results/binary.csv) · [Lower bounds](results/repeat_contribution.csv) · [Code](src/repeat.py). The integer check enumerates possible group sums and sums of squares at displayed precision, enforces equal parity for each pair, checks whole-cohort rounding, and applies integer and covariance constraints to the possible extra counts. Only aggregate lower bounds are reported.

## Why a small subgroup P value is still possible

Supplementary Table 2 reports p < .05 for the group comparison. Over the permitted moment combinations the ordinary pooled t-test gives p = .152–.166 and Welch gives .088–.102. But the paper allows the Mann–Whitney test after normality assessment. Two **artificial examples** with the same group sizes, sums and sums of squares, compatible with the printed summaries and with a failed normality screen, give tie-corrected two-sided rank-test p-values of **.0416 and .2435**. We deliberately searched for opposing examples. They prove the summaries alone cannot determine the rank result. They do not verify the authors' exact P value. [Synthetic example statistics](results/synthetic_ranks.csv) · [Generation code](src/synthetic.py)

## Multiplicity changes the reading

Table S3 has 25 displayed correlations. Using the ordinary two-sided Pearson reference at n = 104, the count correlation gives p ≈ .0485. The authors describe it as lacking correlation in the prose. Their Methods call a correlation weak starting at 0.3. The distinction between strength and nominal significance matters.

The pentosidine coefficient of −.23 corresponds to p ≈ .0188, or .471 after multiplying by 25. For vitamin D, −.30 corresponds to .00197, or .0494 adjusted. At two-decimal rounding, the adjusted value can be **.041–.059**. The required absolute coefficient is .29965. This is an illustrative family, not a retrospective declaration of confirmatory endpoints. Counts with many zeros may especially strain the usual Pearson reference. [Calculations](results/family.csv)

**Impact 5/10** for fracture endpoint selection. High confidence in the conditional arithmetic, low in the time window and clinical interpretation. Request the exact count definition, number of contributors with a second event, count correlation with repeat events capped at one, and the identity of the group test. A prospective recurrent-event analysis should distinguish injuries from coded sites and include observed time, mobility and falls.

**Reproduction.** Python 3.10+, NumPy, SciPy and requests. Run `python3 -B src/repeat.py` and `python3 -B src/synthetic.py` in this directory. See [B08c](README.md) for the same source files and additional table checks. The illustrations are generated from scratch and export only aggregate test statistics.

[B08k · What fracture history can explain about vitamin D](vitamin.md)
