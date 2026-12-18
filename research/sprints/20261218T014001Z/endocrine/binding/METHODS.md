# Reproducing H03

AI-assisted exploratory survey reanalysis · 18 December 2026

## Measurements

* Directly inspected CDC public-use data and codebooks for [TST_H](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2013/DataFiles/TST_H.htm), [TST_I](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2015/DataFiles/TST_I.htm), [P_TST](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_TST.htm), [TST_L](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/TST_L.htm) and [BIOPRO_L](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BIOPRO_L.htm). Main fields are LBXSHBG, LBXLUH, LBXFSH, LBXTST, LBDTSTSI and albumin LBDSALSI. [Five SHBG manuals with precise PDF locators](methods.csv). Total T converted with 3.47 nmol/L per µg/L or .0347 per ng/dL when SI was absent. One mIU/mL LH equals one IU/L.
* Survey weights WTMEC2YR in H and I, WTTSTPP in P, WTPH2YR in L. Positive weights only, available paired assays. H03a used common albumin, T, LH and SHBG observations. The H01 counts for H03c require only T and LH. H03f includes all available SHBG in the age and BMI comparison. All statistics are cross-sectional. L and P can differ in selection for sample collection and subsequent analysis. [Input hashes and links](../../T19/manifest.csv) and [H01](../).
* The German [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC9217903/#Tab2) and [prior dissertation](https://doi.org/10.18725/oparu-37992) define the age and SHBG targets. See [B06](../../hormones/). Use age moments for the whole cohort, SHBG from the measured subset and the published SDs as population targets. No joint age–SHBG distribution was supplied. The nearby [NHANES study, classification and covariate sections](https://pmc.ncbi.nlm.nih.gov/articles/PMC13833625/) uses 300 ng/dL and LH 9.4, with a sensitivity at 8.6. It already relates metabolic burden to T, SHBG and LH in overlapping L data and adjusts for session. Its independent clinical series has different recruitment criteria. Neither serves as validation of the German comparison.

## Computation

The free T estimate uses a single-affinity mass-action approximation. With T, free T f and SHBG S in nmol/L, albumin A in g/L and N = 1 + 36,000 A / 69,000, solve `T = Nf + S f/(1+f)`. The positive root is evaluated in a form that avoids subtracting nearly equal numbers and checked by substitution. Fixed A=43, changing the mass to 66,500 and varying the affinity are sensitivities. [Vermeulen et al. abstract](https://pubmed.ncbi.nlm.nih.gov/10523012/), [Iwamoto cohort analysis, physical characteristics and hormone levels paragraph](https://pmc.ncbi.nlm.nih.gov/articles/PMC6276698/) for the affinity assumptions, [laboratory implementation, delta calculation](https://pmc.ncbi.nlm.nih.gov/articles/PMC5545775/) for the 69,000 convention. [Comparison against equilibrium dialysis, abstract](https://pubmed.ncbi.nlm.nih.gov/29618085/). [Fixed albumin comparison, abstract](https://pubmed.ncbi.nlm.nih.gov/23543029/). This is a model, with no assay validation in SBMA.

Exponentially tilt the initial weights separately by group to match first and second moments. Linearization projects each outcome on the calibration variables before clustering. Keep all masked survey strata and sampling units for variance estimation. The point-change SE uses the difference in influences to preserve covariance across calibrations. [replicate.py](replicate.py) separately fits standardized moment residuals with a trust-region solver and recalibrates after dropping each sampling unit within strata. Compare this variance to the primary linearization. The effective n shown is 1 divided by the sum of squared normalized weights. Survey intervals use t critical values and fixed clinical targets. The 27 clinical perturbations combine separate t intervals for two means and a chi-square interval for SHBG SD under a normal assumption. They probe sensitivity only. Model-based associations and subgroup comparisons are exploratory with no multiplicity adjustment.

## Rerun

Use Python 3.10+, NumPy, pandas 2.2.3, SciPy and SymPy. Keep [community.py](../community.py), [sources.py](../../T19/sources.py), [design.py](../../T19/design.py) and their manifest in their relative paths. Run the following in order.

```sh
python3 -B profiles.py
python3 -B replicate.py
python3 -B periods.py
python3 -B scale.py
python3 -B plot.py
```

To use local inputs instead of CDC, pass the directory as the first argument to each of the first four scripts. Include the seven files per period H, I, P, L in the manifest plus RXQ_RX_L.xpt and BIOPRO_L.xpt. The last two hashes are embedded in the corresponding loaders. No survey records are written. The [mathematical bounds](limits/) use only the published summaries and can run separately.
