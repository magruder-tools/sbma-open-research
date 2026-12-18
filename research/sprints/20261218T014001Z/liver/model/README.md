# R08 | Could liver fat alone explain the NIH RGMA association?

AI-assisted preliminary sensitivity analysis · 18 December 2026 UTC · [Liver evidence and scale check](../association/) · [Earlier BP-02 projection argument](../../../../biomarker-cross-checks/METHODS.md#7-shorter-route-to-bp-02)

**The answer turns on the overlap of the two studies.** If all 13 thigh and liver pairs visible in the earlier NIH figure entered the later 14-pair protein analysis, and the additional liver value was in the earlier reported range, ordinary linear adjustment for liver fat alone could not remove the inverse association of RGMA with thigh fat. Its partial correlation would have magnitude at least **.406**. With only 12 shared observations we can construct a counterexample. We do not know which observations were shared or whether both reports even use the same thigh endpoint. No adjusted patient result is claimed.

This question matters if a protein is being considered a marker of muscle injury in a multisystem disorder. Persistence after adjusting for one liver measure could leave many alternatives, including age, general illness, other metabolic factors, technical effects or a common cause. There is no inference about causal mediation.

## R08a | A conditional test with one missing observation

**10:47 prediction following R06, 10:50 result.** The earlier figure's apparent R² of .43 implies a much stronger liver–thigh correlation than the literal printed r. We predicted that even after making that change, the inverse RGMA association would survive adjustment under the overlap scenario above.

* [Guber et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/#F1), Figure 1B p. 2485, shows 13 distinct symbols. [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/#T2) lists liver dome fat 17% (SD 14, range 3–44) for the group of 14. [R06](../association/) estimates r ≈ .657 on the plotted symbols. Assume the extra measurement, if any, is between 2.5 and 44.5%, allowing rounding. Initially put no restriction on the extra thigh measurement.
* [Tebbenkamp et al. 2024](https://insight.jci.org/articles/view/176383), Methods p. 11, identify the earlier NIH study. The [supplementary workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 row 40, gives RGMA–thigh r = −.80345. Allowing rounding, set a = .803445. The 14 pairs are inferred from t and P under the [ordinary Pearson model](../../traits/). Table 1 lists 15 cases.
* We inspected both reports, the earlier figure and the later workbook. Assume the same visits, coding and linear endpoints on all shared observations, an intercept and a single liver covariate. In particular, MRS of selected voxels and MRI of segmented muscles should not be silently interchanged.

| Scenario at two pixels of error | Upper bound on absolute liver–thigh r | Minimum additional R² from RGMA | Minimum magnitude of inverse partial r |
|---|---:|---:|---:|
| All 13 plotted, plus one in the stated liver range | .759 | .070 | .406 |
| Also require reported sample SD in all 14 | .726 | .118 | .500 |
| Use population SD convention instead | .749 | .084 | .439 |
| One hidden duplicate, 14 shared | .734 | .108 | .483 |
| All 13 plus one, both measures allowed 0–100% | .822 | 0 | No sign guarantee |
| Any 12 plotted, plus two in the stated liver range | .876 | 0 | No sign guarantee |

Upper bounds rounded up, lower bounds down. The SD rows impose an additional assumption that the full 14-pair liver dispersion satisfies the earlier rounded summary. The duplicate row is an alternative interpretation of the original plot. These are sensitivity scenarios. A surviving sign and a nominally significant result are separate questions. With 11 residual degrees of freedom, a magnitude of .406 would give P about .17. Allowing four pixels on markers and three on axis endpoints still gives a .34 partial-correlation floor in the 13-plus-one range scenario. No precision assumption covers changed visits or outcome definitions.

### Calculation

Write r₀ for an upper bound on the magnitude of the correlation in the shared part. Suppose a fraction f of the full centered liver sum of squares is attributable to expanding that part. For any extra thigh values, Cauchy–Schwarz on the retained and added directions gives

    r_full² ≤ f + (1 − f) r₀².

For n existing observations with centered sum of squares S, adding m liver values at deviations dᵢ from the existing mean adds exactly

    D = Σ dᵢ² − (Σ dᵢ)² / (n + m).

This convex expression is maximized at endpoints of the allowed box. Check each possible count at the upper endpoint and both endpoints of the uncertain existing mean. Use the resulting D upper bound and an S lower bound in f = D/(D+S). With both variables bounded, maximize r₀ cos α cos β + sin α sin β where the squared sines are the loss fractions. For r₀ < 1 an interior positive pair cannot be a maximum. The code checks both outer edges and the origin.

The [R06 angle method](../association/) accounts for errors in each symbol coordinate. The independent axis endpoint allowance increases uncertainty in the mean and norm estimates. A single positive linear rescaling does not change a correlation. We do not propagate publication or sampling biases.

Let b be the resulting bound for absolute liver–thigh correlation. By the same projection principle used for creatinine and CK in BP-02, if b < a the residual association must stay negative. The full regression contains RGMA and hence explains at least a² of outcome variation. The liver-only fit explains at most b². The partial magnitude is therefore at least √[(a²−b²)/(1−b²)]. This comparison is with liver alone. The evidence does not bound a joint model with several additional predictors.

## R08b | Is the breakdown at 12 just a loose inequality?

**10:51 challenge.** No. Taking 12 of the visible pairs, there is at least one subset where adding two wholly hypothetical identical observations at 44% liver and 65% thigh gives r above .82. Such a correlation permits the observed RGMA–thigh value with zero partial association. Choose the RGMA–liver correlation equal to the RGMA–thigh correlation divided by the liver–thigh correlation, and use mutually orthogonal residuals. The construction tests possibility, without suggesting that these observations existed. It uses the range condition only.

Even with all 13 shared, allowing the extra liver measurement in [0,b] weakens the proof as b increases. At two pixels the one-variable guarantee ends near b = 54.63%. That is where the bound loses force. It is not a disease threshold.

**Current impact 4/10** for R08a–b. High confidence in the conditional inequalities, low confidence in the required overlap. **Potential 6/10** if source metadata establish the endpoint and shared observations and a prespecified comparison tests both liver and muscle explanations. The simplest request is the actual correlation of the liver and thigh measures on the protein-analysis rows, the exact imaging definition and the case-specific quantification count. No overlap modeling would then be needed.

### Replay

Use the [R06 environment and original 2017 PDF](../association/), with that sibling folder present. Run

    python -B omitted.py PMC5729799.1.pdf
    python -B challenge.py PMC5729799.1.pdf

[Scenario bounds](bounds.csv) · [Counterexample grid](hypothetical.csv). Synthetic additions are explicitly labeled in the headers. The nominal P ceiling is for an ordinary partial-correlation t test without multiplicity or selection correction.
