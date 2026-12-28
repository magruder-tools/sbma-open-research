# How much apparent recovery comes from the choice of control?

**Closeout, 28 December 2026 UTC · Exploratory secondary analysis.** [Predictions](holdout-plan.md) · [Input files and checksums](other_inputs.tsv) · [Ratios](results/other_ratios.csv) · [Individual transcript changes](results/other_folds.csv) · [Group summaries](results/other_means.csv)

## Human muscle cultures

In [GSE297069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297069) the intervention is ARD-1676. The SLN transcript encodes sarcolipin. ATP2A1 and ATP2A2 encode calcium pumps. CHRNG encodes a fetal acetylcholine receptor subunit that can rise with denervation. For each comparison divide mean SLN by the indicated group mean, then divide the first group's ratio by the second group's. One means equality of these ratios.

| First group relative to second | SLN / ATP2A1 | SLN / ATP2A2 | SLN / CHRNG |
|---|---:|---:|---:|
| SBMA vs control, both on vehicle | 4.39 | 4.33 | 4.32 |
| SBMA on drug vs control on vehicle | 1.06 | 1.41 | 3.08 |
| SBMA vs control, both on drug | 2.63 | 4.53 | 3.36 |
| Drug vs vehicle, SBMA | 0.24 | 0.33 | 0.71 |
| Drug vs vehicle, control | 0.40 | 0.31 | 0.92 |

**Both comparisons answer useful questions.** The relative SLN / ATP2A1 signal approached the untreated reference, while a difference remained between the two exposed groups. The first ratio of 1.06 divided by the control response of about 0.40 gives approximately 2.63 using unrounded values. The mixed-exposure comparison was added after seeing the other values. The SLN to ATP2A2 ratio fell by similar proportions in both groups on exposure, leaving a substantial between-group difference. SLN itself fell to 41% of vehicle in affected lines and 31% in controls.

**Only two lines per group.** Three libraries per line and condition were first averaged. All four single-line comparisons for each of the three ratios were above one when both groups received vehicle, and again when both received drug. These are overlapping comparisons. On drug the SLN / ATP2A1 comparisons ranged from 1.82 to 5.21. The mixed-exposure comparison ranged from 0.73 to 2.37. For SLN / ATP2A2, exposed comparisons ranged from 1.30 to 127.02. A geometric average of the individual line ratios gives 12.83 for that contrast versus 4.53 using ratios of group means. Treat the magnitude as unstable. The same cultures contribute to the [72-row reanalysis](../lines/), so the two analyses cannot replicate each other.

## Other settings

| Comparison within study | Sln / Atp2a1 | Sln / Atp2a2 | Sln / Chrng |
|---|---:|---:|---:|
| [Mouse age 28 vs 8 months](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145480), 9 vs 8 | 15.14 | 12.91 | 0.93 |
| [Floxed female mice, 10 days unloaded vs conventional](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE273092), 3 vs 3 | 2.33 | 2.87 | 2.04 |
| Same study, 3 days reloaded after unloading vs conventional, 3 vs 3 | 5.76 | 3.65 | 0.51 |
| [Human ALS vs healthy muscle](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215424), 5 vs 5 | 2.61 | 1.30 | 0.07 |

The prediction held. None of the three new mouse contrasts exceeded tenfold for all three ratios. Aging alone in this comparison exceeded tenfold for both pump ratios. Only 4 of 8 young samples had detectable Chrng. Adding 0.1 to each mean moves the age contrast for Sln / Chrng from 0.93 to 3.49. In ALS the SLN mean was lower, yet the ratio to ATP2A1 rose because the pump mean fell more. We used the gene counts and counted the matching circular RNA sample labels only once. The [R6/2 counterexample](external.md) still rules out specificity of the three-ratio pattern to SBMA. Tenfold is a descriptive cutoff chosen after earlier comparisons. These are different muscles, models and measurement settings.

## What is available to test next?

[GSE122261](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122261) describes 23 people, including six with SBMA. Its deposited matrix and [raw-file manifest](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122261/suppl/filelist.txt) agree on 12 arrays, six ALS and six healthy. The listed sizes and standard tar blocking explain the advertised archive size exactly. We checked the manifest and size without downloading the full tar file. There are no listed SBMA arrays to analyze here. This says nothing about the availability of data elsewhere. [Audit](results/archive_check.csv)

## Calculation and limits

Run `python3 holdout.py /tmp/sbma-inputs /tmp/sbma-results` with Python 3.12, pandas and NumPy. The [script](holdout.py) uses published gene counts or expected counts per million across the full matrix. For sensitivity it uses a median of ratios to geometric gene means for rows positive in all libraries, geometric means of within-unit ratios where positive, and removal of one unit per arm with matched removal for paired treatments. Ranges are sensitivity checks. A ratio of means can sit outside the range of paired changes because the weights differ. No clinical inference, raw-read reprocessing or new differential expression significance test is implied.

RNA ratios cannot establish calcium transport or tell us whether lowering sarcolipin would help. There is evidence for benefits of lower SLN in a [severe dystrophy model, Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5648780/), for [worse soleus force in another model, Fig. 4C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5344511/), and for divergent findings in mdx mice ([one study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6240731/), [another](https://pmc.ncbi.nlm.nih.gov/articles/PMC8816636/)). [Pooled healthy human muscle cells](https://pmc.ncbi.nlm.nih.gov/articles/PMC9270280/) also showed impaired substrate use after SLN knockdown. These settings cannot determine the effect in SBMA. The useful next comparison is among SLN protein, both pump proteins, calcium handling and muscle function in the same samples.
