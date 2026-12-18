# H01 | A common threshold is strongly age dependent

AI-assisted preliminary research · 18 December 2026, 08:47–08:56 UTC · **Human survey analysis** · [Forecast before extracting the paired results](forecasts.md)

The androgen sensitivity index (ASI) is luteinizing hormone (LH) in IU/L multiplied by total testosterone in nmol/L. Some SBMA papers call values above 138 high. In a US community survey, **about one in five men** exceeded this cutoff after reweighting to the age mean and SD in a large Italian SBMA series. Among survey men aged 70–79, the proportion was **one in three**.

![Age-specific proportion above 138 with survey intervals](age.svg)

**Why this matters.** [Querin et al., Table 2 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975824/#JNNP2015311305TB2) found 26 of 73 men with SBMA (35.6%) above the reference. They also reported a higher mean in cases than in 60 age-matched local controls, 135.17 versus 82.7. **That comparison is still evidence of a group difference.** A US survey from years later cannot replace the Italian control group or determine the Italian fraction above 138. The similar percentage among US men in their seventies is an age-specific context check, not an age-matched comparison with the entire Italian cohort.

## How stable is the survey estimate?

| US men | Analysis n | Share above 138 |
|---|---:|---:|
| Ages 27–78, survey weights alone | 2,168 | 18.0% |
| Reweighted to age 57.3 ± 10.2 years | 2,168 | **19.7%** |
| No reported diabetes or cancer, same age targets | 1,521 | 19.7% |
| No reported prescription in past month, same targets | 727 | 19.5% |
| Both values at or above detection limits, same targets | 2,141 | 19.9% |
| Fasting morning, same targets | 1,052 | 19.9% |
| Afternoon or evening, same targets | 952 | 18.2% |
| Reweighted to age 55.7 ± 11.9 years as in [Ulm](../hormones/) | 2,168 | 19.4% |

The primary design-based 95% interval is **17.02–22.65%**. Mean product 97.72, interval 93.20–102.23. Lowering the cutoff to 120 raises the share to **25.6%** (22.9–28.5%). The threshold is not unit-free. Using total testosterone in ng/mL without conversion gives a different index.

The proportion above 138 is 13.6% in men aged 30–39 and 34.0% in men aged 70–79. The 20.4 percentage point contrast has a design interval of 11.0 to 29.8. The descriptive estimates dip slightly in the forties. These are different people of different ages. The pattern need not represent changes within a person. The age-band calculations include age 79. The Italian calibration omits 79 and includes ages 27–29.

The 08:47 forecast was 65–90 for the mean and 8–18% high. Both central estimates exceeded those predictions. The forecast of a difference of at least ten points between men in their 30s and 70s held. At 08:54 a different reader, join, optimizer and variance estimator agreed. This replicates the calculation on the same sample.

**Impact 6/10.** High confidence in the numerical result, moderate relevance outside this survey. A study designer should report the full continuous distributions and age-specific comparisons on the same assays. Avoid treating the fraction exceeding 138 as a count of people with proven receptor resistance. **Potential 8/10** if a matched external study with longitudinal hormone measurements and direct markers of androgen action can separate altered regulation from age, binding and assay effects. No diagnostic rule or individual inference follows.

## Data and reproducibility

* [NHANES August 2021–August 2023, TST_L](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/TST_L.htm), first published October 2024. LBDTSTSI, LBXLUH, LBXSHBG, LBXFSH, detection flags and WTPH2YR. Total T by isotope dilution LC–MS/MS and [LH by electrochemiluminescence immunoassay, method 1048](https://wwwn.cdc.gov/nchs/data/nhanes/public/2021/labmethods/TST-L-MET-508-LUH.pdf). A mIU/mL equals one IU/L. The primary calculation uses the released SI variable. Recomputing T from ng/dL with ×.0347 or using molar mass 288.4244 gives 19.62% instead of 19.68%. The supplied SI measure is rounded. The absolute discrepancy from ×.0347 is under 0.05 nmol/L in 2,166 of 2,168 records. Using ≥138 instead gave the same weighted result at displayed precision.
* [DEMO_L](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/DEMO_L.htm) and [RXQ_RX_L](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/RXQ_RX_L.htm). The latter records use without drug names. Exogenous androgen use cannot be isolated. The no-prescription group is selective. This survey comparison was not conditioned on SBMA status. Of 2,329 examined men in the age range, 2,235 had positive phlebotomy weight and 2,168 had both assays and weight. No imputation beyond CDC conventions. [Availability](results/availability.csv)
* The code exponentially tilts the phlebotomy weights to match mean age and the second moment in each specified subset. Effective weight-based n for the primary estimate is 1,188. Largest weight 0.34%. No detailed age distribution was supplied for calibration. Age targets treated as fixed. Full strata and masked sampling units enter the variance calculation with zero contributions outside the analysis group. The t reference has 15 design degrees of freedom in the main comparison. Proportion intervals use a logit transform. The other subgroups are sensitivity analyses. Cross-sectional selection, survey nonresponse, assay changes, pulsatile LH secretion and medication use remain important.
* [Main results](results/primary.csv) · [Contrasts](results/deltas.csv) · [Independent check](results/verify.csv). Primary share SE in percentage points is 1.320 by linearization, 1.320 by deleting one sampling unit at a time with recalibration and 1.355 by 16 balanced half samples. The latter uses a second XPORT reader and independent numerical root solver. Unweighted n refers to usable records. Weighted fractions are not simple count ratios.

Use Python 3.10+, NumPy, pandas 2.2.3 and SciPy. Keep the sibling [T19 code](../T19/) for [input hashes](../T19/manifest.csv) and [survey estimators](../T19/design.py). Run `python3 -B community.py` then `python3 -B plot.py`. For local-only reads, supply a directory of L-cycle CDC XPT files to community.py. Include the seven L entries in the manifest plus RXQ_RX_L.xpt, whose hash is in the script. For a separate implementation, install pyreadstat (tested 1.3.8), then run `python3 -B verify.py PATH` pointing to the directory with DEMO_L.xpt and TST_L.xpt. The scripts publish only aggregates.

[H02 and H06](paired/) decompose the mean contrasts and test whether the observed pairing adds information.

[H07](bounds/) gives sharp conditional bounds on the missing local control count.

[H04](time/) tests whether a later visit changes how these contrasts look.

[H03](binding/) asks how much of the testosterone contrast changes when the binding protein is also matched.
