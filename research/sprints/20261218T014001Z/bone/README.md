# B08b · Regional bone loss in SBMA and what whole-body scans can tell us

*18 December 2026 · AI-assisted exploratory analysis. Published SBMA summaries plus an independent public-use DXA calibration.*

**03:57–04:30 UTC, verified 07:03 UTC · Impact 5/10.** For researchers choosing skeletal measures, use paired scan types to test fractured-site prediction. High confidence in the public calibration and its limitations, moderate in a regional SBMA difference and low in individual fracture discrimination. Potential 7/10 with independent, prospective site-specific prediction and fall exposure. The Canadian recommendations already describe relative lumbar preservation. See the [prior evidence and failed forecasts](METHODS.md#verification-and-failed-expectations).

The Japanese and Italian studies both suggest lower limb or pelvic bone mineral density (BMD) relative to the spine in men with spinal and bulbar muscular atrophy (SBMA). Their scans measure different anatomy. In **347 men with both scan types** in a US survey, only **31 of 70** in the lowest fifth for femoral-neck minus lumbar-spine BMD were also in the lowest fifth for whole-body leg minus spine BMD. A group-level pattern can be useful for research while the individual rankings diverge.

The practical research implication is to collect **both regional and standard central measurements in the same SBMA participants** when asking if site differences matter for future fractures. The external survey does not measure SBMA outcomes. Its percentile cutoffs have no diagnostic standing.

## The site contrasts in the two SBMA studies

[Kawase et al., European Journal of Neurology, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/#ene70457-tbl-0004), Dual-Energy X-Ray Absorptiometry and Table 4, compared 109 Japanese men with SBMA with 21 healthy men. Whole-body Hologic Discovery A scans supplied bilateral limb averages and a thoracic-to-lumbar spine average. [Querin et al., JNNP, 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975824/), Bone densitometry p. 811, Results p. 812 and Table 3 p. 813, report femoral and L1–L4 values for 61 Italian men with SBMA and 60 controls. Their exact femoral region is unclear.

For each study subtract the spinal mean from the regional mean within each group, then compare these differences across groups. A negative result means a larger peripheral deficit relative to spine in SBMA. Individual site p-values cannot test this contrast.

| Site minus study-specific spine | SBMA | Controls | Difference, g/cm² | 95% interval allowing arbitrary within-person correlation and rounding | Holm p upper bound if correlations ≥0 |
|---|---:|---:|---:|---:|---:|
| Japan, arm | −0.21 | −0.10 | −0.11 | −0.209 to −0.011 | .0162 |
| Japan, leg | +0.19 | +0.30 | −0.11 | −0.234 to +0.014 | .0271 |
| Japan, pelvis | +0.16 | +0.28 | −0.12 | −0.242 to +0.002 | .0271 |
| Italy, femur | −0.22 | −0.06 | −0.16 | −0.331 to +0.011 | .0271 |

The two rightmost columns deliberately answer different sensitivity questions. Under arbitrary correlations only the arm contrast excludes zero nominally, and **none** clears a four-comparison Holm correction at .05. If all observed within-group site-to-spine correlations are nonnegative, all four clear that correction. This secondary assumption is plausible in the reference scans below, unverified in the SBMA samples. The intervals assume independent people and approximately Gaussian site differences. Four-site adjustment does not address all discovery-stage selection.

A proportional analysis also favors a regional difference in point estimates. Ratios of mean region/spine in SBMA divided by those in controls were 0.867, 0.904, 0.894 and 0.863 respectively. Under conservative simultaneous intervals for the two group ratios, only the Japanese arm comparison separates if correlations are nonnegative. None separates under the most unfavorable correlations. See [methods](METHODS.md) for the covariance and rounding bounds.

## Same people, different scans

I used [CDC NHANES public-use examinations](https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?BeginYear=2013). The comparison below includes only men aged 50–59 with all required valid regional, femur and spine scans in 2013–14 and 2017–18. Only files within each survey cycle were joined. The whole-body arm, leg and spine approximations are arithmetic means of left and right limbs or of thoracic and lumbar regional BMD. The dedicated spine variable uses L1–L4. Results are descriptive of the analyzed sample. No prevalence is estimated.

| Same-person comparison | Pearson r | Spearman r | Percent of lowest central fifth also in lowest regional fifth |
|---|---:|---:|---:|
| Whole-body leg vs femoral neck | .695 | .679 | 54.3% |
| Leg minus regional spine vs neck minus L1–L4 | .480 | .436 | 44.3% |
| Leg minus regional spine vs total hip minus L1–L4 | .502 | .467 | 48.6% |
| Pelvis minus regional spine vs neck minus L1–L4 | .285 | .206 | 32.9% |
| Whole-body spine vs dedicated L1–L4 | .898 | .883 | 70.0% |

The leg-minus-spine to neck-minus-spine correlation was .488 in 2013–14 (205 men) and .469 in 2017–18 (142 men). Pooling thoracic and lumbar mineral content over projected area instead of taking a simple mean reduced it to .408. With examination weights, the raw leg–neck correlation was .729 and the correlation of the two differences .500. The estimated drop of .229 had a 95% design-based sensitivity interval of .148–.310, accounting for the shared sample. Subtraction changes the question and can amplify measurement error. This comparison alone cannot isolate instrument error or disease biology.

**How plausible are positive correlations?** Among 2,418 men aged 40–59 with valid whole-body scans in 2011–18, site-to-spine correlations were .608 for arm, .650 for leg and .671 for pelvis. Among 850 men aged 50–69 with valid central scans, femoral neck and total hip correlated .654 and .692 with L1–L4. These sets overlap. Their positive signs motivate a covariance sensitivity analysis without assigning those exact coefficients to patients.

**Could body size explain it?** Japanese cases were 3.2 cm shorter and 0.7 years younger on average. In the US whole-body sample, the corresponding age and height shifts predict +.0047 g/cm² for arm minus spine, against −.11 observed in Japan. Adding the reported −7.05 kg of appendicular lean tissue and +3.28 kg of total fat gives +.0032 for arm, −.0192 for leg and −.0330 for pelvis. These are transported linear slopes at fixed survey cycle and demographic category. They do not estimate a disease effect. Fewer than ten US men were near the SBMA mean profile by a prespecified window, versus 97 near the control profile. The SBMA mean skeletal muscle index of 5.71 kg/m² is below the US sample fifth percentile of 6.88. In particular, **the lean-mass comparison requires extrapolation**. The model cannot exclude altered loading or DXA soft-tissue effects in SBMA.

## What the Italian site counts establish

The coherent reading of the patient rows in Querin Table 3 is 20 femoral-only, one lumbar-only, four both and 36 neither. It accounts for the 22 osteopenia and three osteoporosis classifications in the text. Reading the single-site rows as inclusive would put more patients in both sites than in lumbar alone. Under the coherent reading, using lumbar alone would omit **20 of 25 reported low-BMD classifications**. This is a reconstruction of category totals under the authors’ rule. It does not establish missed fracture cases.

The same exclusive reading of the control counts gives nine femoral-only and six lumbar-only. Among discordant scans the sample odds ratio for a femoral preference in SBMA is 13.3. A two-sided Fisher test gives p=.0134. The conditional odds estimate is 12.36 with a very wide exact interval of 1.23–643. Reassigning one control from lumbar-only to femoral-only gives p=.0628. If only control rows were inclusive, p=.0690. Comparing any low BMD regardless of site yields 25/61 versus 18/60, p=.255. All of these comparisons are exploratory.

This site asymmetry can occur outside SBMA. In [Lu et al., 2016, Tables 1–3](https://pmc.ncbi.nlm.nih.gov/articles/PMC4855183/), men aged 50 or older had lower femoral neck T-scores than lumbar T-scores. Classification varied by reference database. Degenerative spinal changes and anatomical or technical differences are alternatives.

A second caveat concerns the Italian scale. If the same BMD values B were converted with one fixed reference T=(B−A)/S, the ratio of their SDs and the ratio of their ranges would both equal S. In the SBMA group, allowing for displayed rounding, these intervals are **0.134–0.142 versus 0.091–0.097** for lumbar and **0.185–0.195 versus 0.253–0.275** for femoral data. A single affine conversion of the same site summaries cannot explain both. Different regions, minimum versus average scores, reference implementations, subsets or transcription could account for this. The published classifications should remain source-specific until clarified.

## What would change the decision?

The [ISCD adult positions](https://iscd.org/learn/official-positions/adult-positions/) distinguish standard central diagnostic regions from whole-body regional measurements and favor Z-scores in men younger than 50. The [Japanese lumbar](https://link.springer.com/article/10.1007/s00774-013-0447-8/tables/6) and [proximal femur](https://link.springer.com/article/10.1007/s00774-013-0447-8/tables/7) reference tables also distinguish region, instrument and sex. Regional or mixed-site T-scores require clarification of the site and reference before clinical interpretation. Both SBMA cohorts include or can include younger men. These observations are about comparability, without adjudicating care against a foreign guideline.

Kawase reports 18/109 at or below a baseline T-score of −2.5 and 27/109 reporting an interval fragility fracture in Supplementary Table 4. If they refer to the same cohort, even perfect overlap leaves **at least nine interval fracture reporters outside that baseline category**. The continuous T-score association in Supplementary Table 5 cannot supply this missing cross-tabulation or establish which bone site predicts a fracture. The paper describes standardizing continuous covariates. Its odds ratio should not automatically be interpreted per one raw T-score point. The exact anatomic T-score source is unclear. Its interval endpoint includes toe and finger fractures.

The original studies support investigating regional differences. They leave unresolved whether limb loading, bone structure, body composition, spinal artifacts or falls drive the pattern. The most informative follow-up is a paired analysis reporting scan regions, side selection, exclusions, normative reference, age-appropriate scores, site covariance and fractures by location with contemporaneous fall exposure. Test whether regional measures add information to central DXA and mobility measures. Whole-body regional DXA cannot by itself demonstrate cortical-selective loss.

[Methods and verification](METHODS.md) · [Forecasts](forecasts.md) · [Results](results) · [Public-source hashes](source_hashes.tsv)

[Related B08c check of the baseline functional rows](tables/)
