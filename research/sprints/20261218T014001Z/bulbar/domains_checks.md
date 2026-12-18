# W11 | Checks on covariance, uncertainty and alternative explanations

AI-assisted, preliminary · 18 December 2026 UTC · [Main result](domains.md)

## How large is the observed average?

Consider a reference calculation in which one randomly reorders the observed changes in each component independently. This keeps each distribution, its ceiling effects and its ties, while breaking links between components. Under this procedure any pairwise Pearson correlation has mean zero and variance 1/(n−1). Distinct pairs have zero covariance even when they share one component, by conditioning on the shared column. For weights wᵢⱼ = sᵢsⱼ the exact SD of the weighted mean is therefore

**√[Σwᵢⱼ² / (n−1)] / Σwᵢⱼ**, summing over unordered pairs.

With 41 and 54 pairs respectively, this SD would be about 0.055 and 0.044 for changes. The observed averages of about 0.044 are roughly **0.8 and 1.0** such SDs above zero. This shows the scale of random variation. It gives no test of whether every pair is independent. Reordering breaks relations to age and starting severity too.

For the [US workbook](https://doi.org/10.1371/journal.pdig.0001416.s001), exact re-pairing of walking against the remaining score gives two-sided Pearson probabilities of 0.0095 at baseline and 0.842 for 12-month change among all ten. That difference between probabilities is **not** a test of the difference between the two correlations. The eight-person sensitivity subset was selected using final totals, so its re-pairing probabilities are descriptive only.

## Common weighting and ceiling checks

Changing variances changes the weights in the average. W11 also asks whether the average baseline correlation would still exceed the change correlation **using change weights throughout**.

Write A for the baseline total variance minus the sum of its component variances and D for the corresponding quantity for changes. Use doubled pair weights x = 2sᵢsⱼ at baseline and d at change. For each pair let r be its baseline correlation and assume r ≥ −c. Since Σxr = A, for any λ ≥ 0,

**Σdr ≥ λA + Σ min(0, dₗₒ − λxₕᵢ, −c(dₕᵢ − λxₗₒ)).**

The subscripts denote the endpoints of the rounding ranges. The code chooses λ at the intersections of the last two lines in each minimum. Subtract D and divide by the sum of the change weights, using adverse bounds. With nonnegative baseline correlations this forces a drop of at least **0.250** in 2015 under W10 and **0.101** in 2022 even allowing the alternative rounded divisors. Allowing baseline correlations down to −0.30 reduces the lower bounds to 0.178 and 0.012. Those floors are assumptions. With unrestricted signs the 2022 case remains unresolved. The 2015 triangle check in the main report allows either sign.

The breathing item in 2015 was near the ceiling at 3.8 of 4 at baseline. Removing it leaves the SD of the other four domains' sum between the total SD minus the breathing SD and the total SD plus the breathing SD. This gives a conservative baseline average of at least 0.336 and a change average of at most 0.276 under W10. Other ceiling effects and limited variation remain.

## Can a simple model reproduce these moments?

For 2015, yes. A mathematical example in the script assigns every pair of baseline domains correlation 0.454254. For each domain independently conditional on baseline, let centered change equal b times its own centered baseline plus an independent zero-mean error. If x, y and d are the domain SDs at baseline, follow-up and change, set b = (y² − x² − d²)/(2x²). The residual variance d² − b²x² is positive for each. The resulting total SDs are 6.940, 6.151 and 2.646 within the allowable ranges. The slopes are negative. This example matches **second moments only**, allowing regression toward the mean without related residual change. It does not recover the bounded integer scores or reconcile visit means.

A stronger illustrative restriction would explain all shared variation across the two visits with one linear person factor. Domain-specific disturbances could persist within each domain, with no cross-domain covariance. For such a model, some common multiple b of baseline can remove the shared factor's contribution to total change, since the shared loading on baseline total must be nonzero when A > 0. At that b, the total variance of adjusted change minus its component variances cannot be positive.

If B is the corresponding follow-up variance difference, define H = (B − A − D)/2. For any b the adjusted difference is D − 2bH + b²A. Its minimum is D − H²/A. With 2022's reported mean changes and SRMs, that minimum remains positive even allowing any physically possible paired follow-up tongue SD instead of the inconsistent 3.4 and allowing the alternate rounded scale divisors. The conservative lower bound is only 0.007 in squared composite units. The 2015 rounding ranges allow a fit. This is an **exact moment** restriction. The estimates fluctuate in finite samples. It would be unjustified to reject one common underlying disease process or infer a second biological mechanism.

A related check assumes the same absolute independent measurement-error variance at both visits, also independent of true change. Then reliability at baseline must be at least 1 − d²/(2x²). The 2015 total would require about 0.927 at the central SDs. [Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/#T3) reports a 1–3 week retest ICC of 0.910 (95% interval 0.811–0.958) in a **different** Japanese subgroup of 26. Its SDs cannot be transferred directly. This does not rule out measurement noise.

## Other studies, choices and timing

These forecasts and post hoc checks are from December 18, UTC.

* **03:09:08, W11.** Having seen the Japanese source rows, I expected average change correlations at least 0.10 below baseline in both studies. A rough 2022 calculation was already known. Both tables supported that expectation under the stated assumptions. A secondary question was whether giving walking speed more weight always raises the observed SRM. At the 2022 printed centers, adding half another standardized walking component gives a lower bound of 0.461 versus 0.453, by the triangle inequality for SDs. For 2015 the trunk SRM also slightly exceeds the total SRM under W10. This is in-sample arithmetic. It cannot show that such weights improve responsiveness to a treatment.
* **03:11:14, W11b.** Before retrieving additional reports I expected lower correlations for changes and values below 0.15 near one year, below 0.20 at 18–24 months. I found no clean independent five-domain replication. [Zanovello et al., Tables 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13427789/#Tab2) give half baseline SDs and anchor contrasts, insufficient for all the change variances. [Shrader et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC4531056/#tbl2) report pre- and post-treatment SDs for the Adult Myopathy Assessment Tool and its two parts but lack SDs of those changes. A targeted registry check included [NCT06411912](https://clinicaltrials.gov/study/NCT06411912?tab=results), [NCT00303446](https://clinicaltrials.gov/study/NCT00303446?tab=results) and [NCT02024932](https://clinicaltrials.gov/study/NCT02024932?tab=results). The matching components were unavailable in those result listings. This was a targeted search.
* **03:12:32 and 03:29:39, W11c and h.** [Huggett et al., Figures 2 and 3 and neighboring text](https://pmc.ncbi.nlm.nih.gov/articles/PMC11666247/#F3) report annual changes and show mean and SE by domain and item. I checked the [677 × 271 image](https://cdn.ncbi.nlm.nih.gov/pmc/blobs/9514/11666247/0bcefb528538/WNL-2024-103512f3.jpg). The annual mean sums read from the two panels are about −1.48 and −1.49, near the reported −1.5. Yet the single breathing item gives roughly −0.05 versus −0.075. Shared timing, standardization and denominators are unclear. Using n = 229 from the separate slope figure would suggest r̄ of 0.036 for full-scale changes, versus 0.185 if n were 157. The predicted stronger within-domain item agreement for lower limbs than bulbar was reversed at visual centers and unstable to half-pixel shifts. I dropped these estimates as evidence.
* **03:25:27, 03:26:08 and 03:27:28, W11d, e and g.** Short-interval covariance was unavailable. The independent-residual explanation for 2015 survived allowing rounded moments. The single-factor exact-fit check for 2022 failed as predicted, with the qualifications above.
* **03:31:25, W11i.** I knew the US workbook existed, its sample was small and final counts differed before checking the item against the remaining score. Both prespecified versions met the baseline and change forecasts. The six-month check was undefined. This differs from the original five-domain test.
* **03:33:09, W11j.** I expected altered weights alone to fail in 2015 and the 2022 case to be sensitive to rounding. The triangle check confirmed this. A numerical search for a tighter matrix bound added no decisive unrestricted 2022 conclusion. The reported calculation uses the explicit inequalities above.

## Reproduction

Python 3.10+ with no packages suffices for `python3 -B domains.py` and `python3 -B domain_figure.py`. The latter is a sensitivity analysis of approximate visual inputs. For the independent workbook check, install openpyxl and run `python3 -B walk_split.py` or supply the local S1 workbook path as its only argument. It checks the source digest and headers. Only aggregate output is produced. No source files are included.

[Main code](domains.py) · [Output](domains-results.txt) · [Figure sensitivity](domain_figure.py) · [Figure output](domain_figure-results.txt) · [Workbook code](walk_split.py) · [Workbook output](walk_split-results.txt)
