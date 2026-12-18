# R09 | How much would tying low RGMA readings change the NIH thigh association?

AI-assisted preliminary analysis · 18 December 2026 UTC · [Detection and ranking](../) · [Earlier liver and thigh study](../../liver/association/) · [NIH denominator](../../traits/)

**The reported inverse correlation is difficult to reproduce if low assay readings lose their ordering.** Under a common detection limit, the NIH ROC steps suggest two or three cases above that limit. If the 14 imaging observations include the 13 thigh measurements visible in the source study, at least **six** above a tied low value would be necessary to reach the published correlation magnitude after censoring. Even the most favorable assignment of the remaining observations cannot compensate. These are separate assumptions. Neither the actual detection count nor the imaging overlap is known.

A biochemical signal below a conventional detection threshold can carry real information. This result makes low-end repeatability central to a replication. It does not show that the discovery assay failed or that values should be discarded.

## R09a | A check that requires no record linkage

**Forecast 10:50, result 10:52.** [Tebbenkamp et al. 2024](https://insight.jci.org/articles/view/176383), [workbook Fig4 row 40](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), report RGMA versus thigh fat fraction r = −.80345, P = .0005371. Under an ordinary Pearson test the statistics imply 14 pairs. Let a = .803445 allowing for rounding. Suppose all readings below one threshold are set to one common value. Subtract this value. The resulting predictor X is nonnegative, with at most k positive entries among n observations.

For any nonnegative outcome Y with positive mean, sample coefficient of variation CV = SD/mean and negative Pearson correlation r with X,

    |r| ≤ √[(n/(n−1)) k/(n−k)] / CV.

The unnormalized inverse covariance is bounded by mean(Y) ΣX since ΣXY ≥ 0. The centered sum of squares of X is at least (1/k − 1/n)(ΣX)² by Cauchy–Schwarz. Combining the two inequalities proves the bound.

| Observations above a tied floor out of 14 | Largest possible thigh SD/mean consistent with magnitude .803445 |
|---:|---:|
| 1 | .3583 |
| 2 | .5274 |
| 3 | .6746 |
| 4 | .8169 |

Limits rounded up. Ask the study team for **two aggregates on the 14 rows**. How many readings were above the applicable threshold, and what was the SD/mean of the untransformed thigh outcome? If there were only three and the ratio exceeded .675, the published inverse magnitude would require distinctions lost by tying the low values. No assumption about a second study is necessary for this test.

[Guber et al., Neurology 2017, Table 2 p. 2484](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/#T2) give 30% mean and 24% SD for thigh fat in group B, a ratio of .80. Even 23.5/30.5 ≈ .77 exceeds .675. This historical spread is a benchmark. The later paper cites this NIH study in Methods p. 11. It does not establish that these group summaries hold for the 14 protein–imaging pairs, or that averaging two muscle spectroscopy voxels is the precise measure analyzed as thigh MRI.

## R09b | The strongest possible Pearson result after tying

The [reported pooled detection percentage and ROC areas](../) give conditional upper bounds of four above-limit RGMA cases from the area alone and two or three using [Supplemental Figure 2](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf#page=2) under two axis assignments. These calculations assume the same 15 cases and 15 controls in the ROC and detection data, one monotone threshold, and the 14 imaging observations drawn from those cases. The pooled percentage alone would permit substantially more above the threshold.

For a stronger sensitivity analysis use the 13 visible outcome values in [Guber Figure 1B, p. 2485](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/#F1). Use **only the marginal distribution of the thigh measure**. We do not pair individuals across studies. Suppose a number of these measurements carried over unchanged. Allow all other outcomes to be arbitrary nonnegative values, without even an upper bound of 100%.

| Shared outcome values | 2 above | 3 above | 4 above | Smallest k the bound does not exclude |
|---:|---:|---:|---:|---:|
| 13 of 14 | .451 | .557 | .659 | 6 |
| 12 of 14 | .514 | .635 | .733 | 5 |
| 11 of 14 | .588 | .708 | .817 | 4 |
| 10 of 14 | .661 | .795 | .915 | 4 |

Entries are **upper limits on the magnitude of a negative correlation** rounded up. We allowed any choice of shared values, any assignment to assay ranks, any heights above a tied value, two pixels of uncertainty per marker and two at the zero axis. With 13 shared, even five high readings give a limit of .737. Six permit .823 by this bound. A hidden fourteenth symbol directly behind a visible one gives ceilings of .448, .554 and .656 with two, three and four above, respectively.

The direction matters. A few high readings could have a much larger **positive** association with an outcome that also has a long upper tail. No analogous result about the positive creatinine association follows from this calculation.

## R09c | What has to be lost in the transformation?

Let the original inverse correlation be at least a in magnitude, and the most favorable inverse correlation after censoring be b < a. The centered predictor must rotate by at least acos b − acos a. Ordinary monotone censoring cannot give a negative correlation between the original and censored reading. Thus at least

    sin²(acos b − acos a)

of original centered RGMA variation cannot be explained by a linear regression on the tied version alone. Under the 13-shared scenario, the lower limits are **20.1% with two above, 11.3% with three, and 4.5% with four**. This is a sample-level variance comparison. It does not measure noise or how much biology lies below a threshold.

With two readings above the limit, a magnitude of .45044 would not even give nominal P < .05 using the ordinary t reference for Pearson r with n = 14. Ties and selection make that reference questionable. No formal test on the censored assay is claimed.

## R09d | Derivation and challenges

For a given vector Y, sort its elements ascending. The optimum assigns the k positive predictor entries to the lowest k outcomes. This follows by rearrangement. Let SS denote centered sum of squares. The exact optimum squared is

    1 − SS(largest n−k outcomes) / SS(all outcomes).

To see this, fit a separate mean to each of the k lowest values and one pooled mean to the remaining group. All residual variation comes from that group. Choosing positive heights equal to the pooled mean minus each of the k lowest outcomes attains the fit with an inverse slope. Ties can reduce the number of strictly positive heights.

**Unknown outcomes.** For m additional outcomes enumerate how many fall in the bottom k. For k ≤ 7 and n = 14 their optimum is zero. Holding the rest fixed, the total SS increases with squared distance from the others' mean. The other n−k high values put that mean at least halfway up the allowed low interval. Zero is the farthest endpoint and leaves the high SS unchanged. For the remaining unknown high outcomes, replacing them by their common mean removes the same within-group variation from numerator and denominator of the residual fraction. It can only improve the fit. This reduces the optimization to a ratio of quadratics in one variable. Check the stationary points, the smallest allowed value and the limit at infinity.

**Reading error.** Use the vertical pixel scale with the zero level at row 619 of the original 1,612 × 2,261 figure. A positive common scale factor cancels. With h shared observations and m others, the centered perturbation norm is at most √h times the per-marker allowance plus √(hm/n) times the axis allowance. Divide by the centered norm of the shared outcomes, a lower bound on the full norm. The arcsine bounds angular error. This argument allows the ordering to change.

**Second method, 10:54.** For a target c after accounting for reading error, minimize SS(high) − (1−c²) SS(all) as a quadratic in all remaining unknown high values. A strictly positive lower bound excludes the target even allowing these values to be arbitrary reals. This independent numerical calculation agreed on all 28 exclusion decisions (four overlaps × seven counts). For 225 artificial problems, nonnegative least squares on every possible support matched the fixed-outcome optimum. Random missing-value stress tests on those artificial problems did not exceed the calculated bounds. These tests check the mathematics, not either cohort.

**Current impact 6/10** for R09a–d. High confidence in the inequalities, moderate in the imaging relevance, low in any exact case-specific detection count until the laboratory report is checked. **Potential 7/10** if blinded repeat assays across this concentration range change the endpoint or confirm usable quantitative signal. Varying plate thresholds, different imputation, a different set of specimens or an outcome transformation could undermine the link to the source results. A useful assay study would compare duplicate low-range readings, a more sensitive orthogonal method and the original platform on the same samples. Compare continuous, tied and prespecified censored analyses before advancing a quantitative endpoint.

### Replay

The linked reports, workbook and figures were inspected. Use the [R06 environment](../../liver/association/), keeping that sibling code. Download the [original 2017 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC5729799.1/PMC5729799.1.pdf) separately.

    python -B support.py PMC5729799.1.pdf
    python -B check.py PMC5729799.1.pdf

[Spread limits](spread.csv) · [Full sensitivity grid](subsets.csv) · [Second-method verification](verification.csv). The blue ROC and assay calculation is [P14](../). All outputs are aggregate. These are conditional reanalyses of small discovery studies and carry no claims about treatment efficacy.
