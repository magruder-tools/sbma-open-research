# M07 · Inputs, assumptions and checks

**Preliminary AI-assisted reconstruction of aggregate correlations.** [Clinical interpretation](M07.md) · [Prespecified and retrospective questions](forecasts.md) · [Reported numbers](serum_pairs.csv)

## A minimal check

Seven printed correlations suffice to check the most robust sign constraint. All apply to the Japanese SBMA cohort described in [Hijikata et al., Table 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4931718/). Grip uses mean power across both hands. CysC is cystatin C and Cr is serum creatinine. The tissue autopsy subset plays no role here.

| Pair | Printed Pearson r | Locator |
|---|---:|---|
| Cr and ALST | +0.424 | [Fig. 1A](https://pmc-oa-opendata.s3.amazonaws.com/PMC4931718.1/ACN3-3-537-g001.jpg), SBMA |
| Cr and modified QMG | −0.499 | [Fig. S1C](https://pmc-oa-opendata.s3.amazonaws.com/PMC4931718.1/ACN3-3-537-s001.docx) |
| Cr and grip | +0.525 | Fig. S1D |
| ALST and modified QMG | −0.226 | Fig. S2C |
| ALST and grip | +0.583 | Fig. S2D |
| CysC and modified QMG | −0.109 | Table S1, row 3 after header |
| CysC and grip | +0.063 | Table S1, row 4 after header |

Run with Python 3.12 and assertions enabled from this directory. The first command only needs a standard Python installation and a pre-existing output directory. The second uses [the listed packages](requirements.txt) and validates twelve outputs. Append `--ocr` for an extra [Tesseract](serum_ocr.py) check of the 16 figure values. Tesseract 5.5.0 was used. Table S1’s five CysC correlations and P values are checked against the DOCX table directly.

    python serum_certificate.py ../cache ../fresh
    python replay_serum.py ../cache

The first command only reads the local [source transcription](serum_pairs.csv). [The complete replay](replay_serum.py) verifies the original [Fig. 1](repeat_inputs.csv) and [supporting file](age_inputs.csv) before recalculation. Hand transcription, OCR and a table reader all agreed on the relevant correlations. No reconstructed participant-level records were used.

**Shared denominator.** Figure 1A specifies n = 65 and Table S1 gives 65 with a footnote excluding one from timed walking. All [21 printed pairs](results/serum_check.csv) are compatible with the indicated sample sizes using ordinary two-sided Pearson tests and rounding to three decimals. Searching each n from 4 to 65, only n = 65 fits Fig. S2A, B and C and Table S1’s CysC versus modified QMG and grip. This supports complete measurements in one cohort. It cannot establish identical analysis sets if transformations, imputation or selective exclusion varied by pair. Fig. S2 says “index” in its caption, labels the horizontal axes ALST in kg and refers to ALST in its explanation. The paper’s Methods describe summed appendicular lean mass as the index. We assume the same ALST measure throughout.

## What a single outcome tells us

Use `r = corr(X,Y)`, `a = corr(Y,A)`, `t = corr(X,A)`, `b = corr(Y,C)` and `q = corr(A,C)`, where X is the biomarker, Y the outcome, A measured ALST and C cystatin C. Calculations require common observations, Pearson correlations on the reported scales, a linear projection with intercept and positive residual variances.

For raw creatinine and the four complete outcomes, the partial correlation after removing ALST is

    u = (r − at) / sqrt((1 − a²)(1 − t²)).

With modified QMG this gives −0.456996. For these input boxes the numerator maintains its sign and the partial derivatives maintain their signs. [The script](serum.py) verifies those conditions and uses all eight corners to bound rounding error. A second computation inverts the three-variable correlation matrix.

Let P denote explained outcome variance from X and A combined. If t is known then `P = a² + (r − at)² / (1 − t²)`. Otherwise a lower bound is `P ≥ r²`. Let L be explained outcome variance from A and C combined, `L = (a² + b² − 2abq)/(1 − q²)`. With A alone substitute `L = a²`. The larger model with X, A and C explains at least P. Thus the absolute partial correlation of X with Y after A and C is at least

    sqrt(max(0, P − L) / (1 − L)).

When this is positive, the sign is that of the known partial after removing A. When t is unknown and r² exceeds L, the sign matches r. This follows by bounding the fitted inner product by the norm of the projection of Y. For an assumed `|q| ≤ z`, substitute `(a² + b² + 2|ab|z)/(1 − z²)` as an upper bound on L. If it reaches one, use zero as a conservative lower bound on magnitude. For an exact input with P > a² + b², erasing the association requires

    |q| ≥ (sqrt((P − a²)(P − b²)) − |ab|) / P.

This is a necessary threshold. Shared correlations across outcomes can further restrict feasibility. The [joint table](results/serum_joint.csv) reports this sensitivity and a conservative variant allowing ±0.0005 rounding in every input. In the 64-person walking comparison the t from 65 men is omitted. It is also unavailable for the creatinine/cystatin C ratio. When the lower bound is zero the sign may be unresolved.

**Nominal tests.** The two-sided ordinary partial-correlation reference uses t with n − k − 2 degrees of freedom for k covariates. This assumes a suitable linear model with independent observations, constant variance and normal errors for an exact test. An ordinal score can violate this. Model-based P values are upper bounds over uncertainty in the reported correlations only. Holm uses ten related outcomes and biomarkers for the ALST analysis and separately for each joint scenario. It does not adjust for searching scenarios, prior studies or selecting the modified QMG finding after inspection. [Estimates](results/serum_partial.csv) · [Graphic](results/serum_outcomes.svg)

## The stronger constraint from grip

The initially reported pairs allow unknown q and `h = corr(X,C)`. The same values must work for all complete outcomes when X is serum creatinine. After removing A, define

    u_i = (r_i − a_i t) / sqrt((1 − a_i²)(1 − t²))
    v_i = (b_i − a_i q) / sqrt((1 − a_i²)(1 − q²))
    w   = (h − tq) / sqrt((1 − t²)(1 − q²)).

For each outcome the residual three-variable correlation matrix must be positive semidefinite. Its determinant requires

    |w − u_i v_i| ≤ sqrt((1 − u_i²)(1 − v_i²)).

[The first calculation](serum_psd.py) intersects the allowed intervals over all four outcomes. The grip–CysC–ALST correlations alone force |q| below 0.90. We cover that entire domain with closed subintervals of width 0.0001 and repeat at 0.001. Each interval includes rounding variation in every printed r. For each calculation use the smallest allowed |u|, called U, and upper bounds V and W on |v| and |w|. If U > VW, minimize `(U − xy) / sqrt((1 − x²)(1 − y²))` on 0 ≤ x ≤ V, 0 ≤ y ≤ W. Check the two boundary optima y = V/U or x = W/U where admissible, otherwise use the corner. The interior origin cannot reduce the minimum. This rectangular enclosure may include infeasible combinations, making it conservative. The fine calculation gives magnitude at least 0.23346 for modified QMG with ±0.0005 rounding and 0.2281 with ±0.001. [All bounds](results/serum_joint_feasible.csv)

**Independent integer proof.** [serum_certificate.py](serum_certificate.py) instead partitions the full square `(q,h) ∈ [−1,1]²`. It uses only the seven correlations above, reverses the sign of QMG for calculation and represents interval endpoints with exact integers. For a given outcome define

    N  = (r − at)(1 − q²) − (h − tq)(b − aq)
    DX = (1 − t²)(1 − q²) − (h − tq)²
    DY = (1 − a²)(1 − q²) − (b − aq)².

The partial correlation is `N / sqrt(DX DY)`. Check whether the lower bound on N is positive and its square exceeds `(233/1000)²` times the upper bound on DX DY. A box also closes if a residual variance must be negative or if grip would require `N_grip² > DX DY_grip`, which is impossible. Subdivide all other boxes. Of 4,077 tested boxes including parents, 2,442 were certified, 616 were excluded and none remained unresolved. The script checks total area. This proves the sign and a strict bound of −0.233 for modified QMG, conditional on the seven inputs. [Exact result](results/serum_certificate.csv)

**Could significance disappear?** Yes. [Illustrative correlation matrices](results/serum_hypothetical.csv) and [their checks](results/serum_hypothetical_checks.csv) match the printed complete-outcome Pearson values within rounding. For given q,h project each outcome onto A, X and C and take mutually orthogonal residuals. Add the ratio column by projection onto outcomes plus an arbitrary residual component. These positive-definite examples describe the algebra of correlations alone. They do not enforce the nonlinear ratio identity, outcome discreteness, ranges, or any biological constraints. The replay checks eigenvalues, rounded source correlations and P values, and regenerates partial correlations by two different matrix methods.

## How much can error in lean mass explain?

**03:24 forecast, 03:26 results UTC.** Let measured standardized ALST be `A = sqrt(λ) M + sqrt(1 − λ) e`. Suppose M is a single latent standardized mass value and the standardized error e is exactly orthogonal in the sample to M, creatinine, cystatin C, modified QMG and grip. Each correlation with M then equals the correlation with A divided by sqrt(λ). The observed grip–ALST correlation requires λ ≥ 0.5825², which exceeds 0.33. To explain the entire creatinine–QMG association by M alone would require λ ≈ 0.424 × 0.226 / 0.499 ≈ 0.192.

[The extension](serum_reliability.py) partitions the entire box `λ ∈ [0.33,1]`, q and h in [−1,1], applying the same exact checks to rescaled inputs. In N, DX and DY replace each unit factor with λ when clearing the latent-mass denominator. For example the rescaled numerator is `(λr − at)(λ − q²) − (λh − tq)(λb − aq)`. Even after joint adjustment for M and cystatin C the modified QMG partial r must remain below −0.230 under this model. [101,599 boxes tested, none unresolved](results/serum_reliability.csv). This is a hypothetical exercise. Ordinary population-level independence does not imply exact orthogonality in a sample of 65. Differential measurement error, regional muscle distribution or a second latent factor could change the result.

## Adding grip strength

**03:32–03:34 UTC, after the primary results.** Residualize all variables on ALST. Write u for creatinine’s correlation with modified QMG and v for its correlation with grip in that residual space. Even if the residual relationship between the two performance measures is unknown, a model of creatinine on both scores explains at least u². The magnitude of the partial correlation with modified QMG after adding grip must therefore be at least `sqrt((u² − v²)/(1 − v²))` whenever |u| > |v|. The sign follows u. For the rounding check use the smallest |u| and largest |v| over their respective input boxes, with an extra allowance for numerical rounding of the stored outputs. [Implementation](serum_grip.py) · [Three measures](results/serum_performance.csv). The extra three-test Holm family is descriptive. It does not account for selecting modified QMG after inspecting the 10 earlier results.

Repeating the calculation after residualizing on both ALST and cystatin C requires assumptions on the two missing correlations q and h. If both magnitudes are at most 0.30, a [separate integer calculation](results/serum_grip_certificate.csv) bounds the final partial r below −0.19. To check the opposite, choose q = h = 0.45 and the residual covariance between grip and QMG that makes the final numerator zero. One compatible positive-definite [example](results/serum_grip_example.csv) has a raw grip–QMG correlation of −0.844. The example respects the rounded Pearson inputs, without enforcing nonlinear ratio or scale constraints. These bounds and examples are conditional exercises, with no estimate of the unreported correlations.

## Source checks

The original paper’s figures, Methods, Results, supplemental DOCX and article-level links were inspected. PubMed/Europe PMC and Crossref records for PMID 27386502 revealed no linked correction on 18 December 2026 UTC. Searches in Europe PMC combined SBMA, Kennedy disease or spinobulbar muscular atrophy with creatinine, cystatin C, lean mass, modified QMG, regression and longitudinal terms. Adjacent evidence and limits appear in [the clinical summary](M07.md). A correction linked to PMID 30787165 was inspected at [PMC7963362](https://pmc.ncbi.nlm.nih.gov/articles/PMC7963362/). These searches do not exclude unlinked updates or another analysis of these data.
