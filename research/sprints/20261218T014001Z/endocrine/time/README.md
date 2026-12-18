# H04 | Does the hormone product compensate for a later visit?

AI-assisted preliminary research · 18 December 2026, 08:51 and 09:20–09:24 UTC · **Prediction missed** · [Trial timing](../../T18/) · [Survey background](../)

In one US survey, men examined later in the day had about 10% lower testosterone (T) and 10% higher luteinizing hormone (LH) than men examined on fasting mornings. Their average product, the androgen sensitivity index (ASI), barely differed. This cancellation is **unsafe to use as a correction for appointment timing**. A second survey failed the specified test of LH. A study that actually repeated measurements in the same men points toward a lower afternoon product at typical SBMA study ages.

## H04a–c | Check in another survey period

The flat product in August 2021–August 2023 (L) was noticed after looking at the data. At 08:51 UTC, before the LH and FSH comparisons for 2017–March 2020 (P), I predicted later LH more than 5% higher and less than 5% change in follicle-stimulating hormone (FSH) in either direction. Other hormone summaries from P had been examined in [T19](../../T19/survey.md). Both point predictions missed. The file for P lacks total T, so **the product could not be retested directly**.

| Age-standardized comparison | Fasting morning | Later | Ratio of means (95% design interval) |
|---|---:|---:|---:|
| P, LH in IU/L | 6.32 | 6.55 | 1.037 (0.951–1.130) |
| P, FSH in IU/L | 7.29 | 7.79 | 1.069 (0.930–1.229) |
| L, LH in IU/L | 6.00 | 6.62 | 1.103 (1.019–1.194) |
| L, FSH in IU/L | 7.48 | 7.79 | 1.041 (0.923–1.174) |
| L, T in nmol/L | 16.09 | 14.49 | 0.900 (0.829–0.978) |
| L, ASI | 96.44 | 96.16 | 0.997 (0.898–1.108) |

P had 1,221 fasting morning and 1,406 later LH observations. L had 1,052 and 952. Adding BMI targets of 28 ± 5 kg/m² gave later LH +4.87% in P and +10.15% in L. P separates afternoon (+0.51%) from evening (+13.89%) before BMI matching. The LH shift divided by the FSH shift was 0.970 (0.904–1.040) in P and 1.059 (1.002–1.120) in L. The latter interval barely misses one in an exploratory comparison. SHBG ratios were 1.006 and 0.992. All of these compare different people examined under different conditions. Appointment selection, fasting, medication, assay differences and sampling variability remain alternatives.

## H04d | Follow the same people

[Brambilla et al. 2009, Methods, Table 1, Fig. 1, T and LH results](https://pmc.ncbi.nlm.nih.gov/articles/PMC2681273/) studied 66 men with up to three visits per period. Morning and afternoon visit blocks came in randomized order. Two samples taken 20 minutes apart were pooled at each visit to reduce pulse effects. Morning and afternoon median LH values were 5.18 and 5.61. The authors modeled hormones on a log scale with age-linear modulation of the diurnal amplitude.

Using their rounded 16:00 to 08:00 ratios at ages 30 and 70, interpolate **log ratios** to age 57.3. The model implies T ×0.846, LH ×1.010 and a geometric product ×0.855. This last quantity follows by adding the two log changes. It is our calculation, with no published joint interval. The LH estimate changes from ×1.18 at 30 to ×0.94 at 70. Evidence for the LH age interaction was weak (P=.0511), and without it the diurnal test had P=.13. The broad result was familiar before this comparison. Full text and figure checked. [Interpolation and rounding sensitivity](paired.csv)

The matching survey comparison on a geometric scale in L is ×1.081 (0.923–1.266) over an age distribution, or ×1.025 (0.901–1.167) at age 57.3 in the simple age model below. Those contrasts use session labels, not two fixed times eight hours apart. Joint uncertainty, differences between populations and measurement methods preclude a formal disagreement claim.

Related evidence was checked at the abstract level. [PMID 3183306](https://pubmed.ncbi.nlm.nih.gov/3183306/) found age differences in LH pulse timing without a 24-hour mean LH change. [PMID 37977226](https://pubmed.ncbi.nlm.nih.gov/37977226/) reports a healthy male T drop of 14.9%. **18 December 2026, 09:48 UTC update** — the [full-text and graph check](serial/) places that maximum at 7 h 40 min with a smaller final change. Its 18.4% LH figure compares an initial value with a daily mean in a mixed report. [PMID 10323397](https://pubmed.ncbi.nlm.nih.gov/10323397/) lacks the needed LH contrast. [PMID 1806473](https://pubmed.ncbi.nlm.nih.gov/1806473/) reported distinct timing of immunoactive and bioactive LH in six men. No pooling.

## H04e–f | Low measurements and age

* LH below 1 was more frequent in the fasting morning group, 2.66% vs 1.02% in L and 2.86% vs 2.03% in P. Both difference intervals include zero. Rarer combinations were too sparse for reporting. Flooring LH at 1 lowered the geometric ratio in L from 1.199 to 1.153. Excluding those results brought it to 1.126. In P these ratios were 1.068, 1.035 and 1.023. The L ratio was 1.235 in men reporting no recent prescriptions before further restrictions. [Sensitivity results](floors.csv)
* After reading the paired study I predicted smaller later LH increases at older ages in both surveys. Fitting a log-linear age by session interaction, the ratio at 70 divided by that at 35 was 0.893 (0.753–1.060) in L and 0.916 (0.739–1.135) in P. Both directions matched, with wide uncertainty. L T showed a smaller proportional decline at the older age, 1.159 (1.012–1.328) for the ratio of ratios. ASI was 1.036 (0.864–1.242). [All age models](age.csv)

**H04a–c 4/10, H04d 5/10, H04e–f 3/10.** High confidence in the survey calculations, low confidence in a transferable timing effect for LH or ASI. For SBMA trial analysts, record clock time, recent food, appointment context, medications and each hormone separately. Potential **6/10** if paired, timed SBMA collections quantify how much of the placebo T pattern is reproducible under a visit change.

## Sources and rerun

[P_TST](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_TST.htm), [P_FASTQX](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_FASTQX.htm), [TST_L](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/TST_L.htm) and [FASTQX_L](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/FASTQX_L.htm) data and codebooks inspected. Use WTTSTPP for P and WTPH2YR for L. Ages 27–78, exam session 0 with at least eight hours of reported fasting by the [T19 rules](../../T19/sources.py) compared with any later session. Calibrate age separately to 57.3 ± 10.2 years per session and outcome. Primary means are arithmetic. Geometric sensitivity uses common LH and FSH observations. Ratios use covariances of linearized log means, masked survey sampling units and t critical values. Age regressions use the survey weights, a linear main effect of age, session and interaction, with exploratory quadratic age and BMI adjustment. [Results](results.csv) include uncalibrated, restricted and alternative windows. Only the primary P predictions tested the advance numerical targets. The many other comparisons are descriptive and intervals are unadjusted.

Keep the [H01](../) and [T19](../../T19/) files. Run `python3 -B survey.py` then `python3 -B shape.py`. The optional first argument is a folder of the seven P and seven L [CDC files](../../T19/manifest.csv) plus RXQ_RX_L.xpt. Scripts write aggregate CSVs only.
