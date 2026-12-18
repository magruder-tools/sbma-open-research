# How much of a vitamin D difference might track fat mass?

**B09a · 18 December 2026, 07:30–07:40 UTC · AI-assisted, preliminary.** A cross-sectional comparison in an external survey of men, with no ascertainment of SBMA. One sample reused from [B08b](../README.md). **Impact 4/10.** For designing a follow-up, measure fat mass, mobility and month of blood draw together. Confidence is high in the reference calculation and very low in transport of the slope. Potential 6/10 if the covariates substantially change a prospective estimate within SBMA.

## The puzzle

In [Kawase et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/), 20 Japanese men with SBMA and a history of fragility fracture had serum 25-hydroxyvitamin D of 13.2 versus 15.8 ng/mL in 89 without that history (Table 3). They also had **3.15 kg more total fat** on DXA, 21.32 vs 18.17 kg (Table 4). Vitamin D and calcium supplement users were excluded (Participants). Baseline samples followed the events summarized by history. Lower activity after injury could affect both measurements. [B08l](../tables/test-choice.md) found the reported test compatible with the summaries. That leaves the issue of interpretation.

**Prediction at 07:30, model specified at 07:36, before obtaining the new survey contrasts.** The 3.15 kg step would correspond to less than half the 2.6 ng/mL difference in a pooled linear model. Also check survey weighting, activity, supplements, half-years of examination, survey cycles and demographic sensitivity. The low lean mass of the Japanese groups was already known to be a poor match. The category-specific slope was an exploratory sensitivity.

## Results

In 2011–18 US NHANES, 2,322 men aged 40–59 had both usable composition and serum D, of 2,418 with composition and 3,357 examined. Models adjusted for age, height, examination half-year, survey cycle, race and Hispanic origin category, and appendicular lean soft tissue (ALST) unless indicated. Changes are associations with 3.15 kg more fat holding the other terms fixed.

| Sample or model | n | Unweighted change in ng/mL (95% interval) | Examination-weighted change |
|---|---:|---:|---:|
| Primary | 2,322 | −0.73 (−0.90 to −0.55) | −0.83 |
| Omit ALST | 2,322 | −0.47 (−0.60 to −0.34) | −0.62 |
| Include supplement intake | 2,322 | −0.61 (−0.76 to −0.47) | −0.77 |
| Also include activity | 2,306 | −0.54 (−0.70 to −0.38) | −0.68 |
| No supplements reported | 1,292 | −0.68 (−0.86 to −0.51) | −0.77 |
| NHANES non-Hispanic Asian category | 403 | −1.62 (−2.29 to −0.94) | −1.68 |

The pooled estimate is **28% as large as** the reported difference. That comparison of magnitudes cannot establish a fraction explained. The unweighted cycle halves gave −0.69 and −0.75. The category-specific result exceeds half the difference. This broad US category pools many distinct backgrounds and exposure patterns. It has no special standing as a proxy for Japanese patients. The primary contrast for examination during May–October vs November–April was +1.88 ng/mL. Geography and recruitment timing can contribute to that difference. The Japanese report gives a study period of June 2015 to December 2022, insufficient to assess balance by month.

Using all the reported differences in age (+1.7 y), height (−0.2 cm), ALST (−0.68 kg) and fat (+3.15 kg) together gives −0.74 ng/mL. The first two are from [Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/ENE-32-e70457-s001.docx). Both group means are inside the convex hull of the four reference variables. Yet **fewer than ten** men are within ±5 years, ±5 cm, ±2 kg ALST and ±5 kg fat of each profile. Ratios of ALST to squared height calculated from group means are 5.54 and 5.76 kg/m² vs a survey fifth percentile of 6.89. A prediction near either group can be driven by model form. Nor does a difference of predictions evaluated at group means in a nonlinear model generally equal a difference in group means of predictions.

No matched controls, incident fractures or links to the Japanese individuals are available here. Residual confounding by activity outside, diet, latitude, illness and health behavior is plausible. DXA eligibility, missing scans, between-assay differences and recruitment also matter. Japanese summaries have their own sampling and rounding uncertainty. No causal or treatment estimate is justified. [B08k](../tables/vitamin.md) addresses a separate repeat-length question.

## Sources, calculation and rerun

Read the [NCHS data user agreement](https://www.cdc.gov/nchs/policy/data-user-agreement.html). This calculation used only official public modules within their respective cycles, for aggregate statistical analysis. [Source URLs and hashes](inputs.tsv) cover each codebook and transport file. No individual records are distributed. [Scan validity details](../METHODS.md) apply. All 12 regional validity flags must be zero and the overall scan complete. ALST sums four limb lean masses excluding mineral. Body mass and height must be available.

- [2017–18 VID](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/VID_J.htm), Laboratory Methodology and Analytic Notes, and corresponding G, H, I waves. LBXVIDMS measures 25(OH)D2 + 25(OH)D3, excludes the epimer and is divided by 2.5 to convert nmol/L to approximate ng/mL. Central laboratory analysis in the Japanese paper does not establish assay equivalence.
- [DSQTOT](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DSQTOT_J.htm), DSDCOUNT and DSQTVD. Model log(1 + positive average daily supplemental D in μg / 10). Code zero if none observed, with an indicator for no positive amount when supplement count is positive or unknown. The 0 to 10 μg contrast holds that indicator fixed. The no-supplements analysis requires a zero count.
- [PAQ](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/PAQ_J.htm), five yes/no items for work, transport and recreational activity, plus hours sedentary. Responses cannot identify UV exposure. [DEMO](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/DEMO_J.htm), RIDEXMON, RIDRETH3, WTMEC2YR, SDMVSTRA and SDMVPSU.
- Solve least squares two ways. Sum linearized coefficient contributions by public sampling unit, center within each cycle and stratum, and multiply each stratum sum of outer products by m/(m−1) for m units, retaining zero contributions. Use a t reference with units minus strata degrees of freedom (62 total). Design intervals describe reference-sample variability under this working model. No adjustment for exploratory comparisons or missingness. Examination weights are a sensitivity check. The unweighted model describes the analyzed sample.

Run `python -B src/fat.py` from this directory with Python, NumPy 2.5.5, pandas 2.2.3, SciPy 1.17.0 and requests 2.34.2, or append local directories holding the named XPTs. The script checks source size and digest and emits [sample flow](results/flow.csv), [comparisons](results/slopes.csv) and [support diagnostics](results/support.csv). The 12 model and sample variants are each reported with both weighting methods. Do not treat these as independent replications.

[How sensitive are the contrasts to curvature and lean mass?](curvature.md)

**08:00 UTC clarification.** [Supplementary Table 1 gives seasons by disease group](season.md). The fracture-history breakdown is still missing.
