# When blood is drawn can change what it means

**29 Dec 2026 · [Earlier plan](activity-plan.md) · [Assay-by-time results](results/activity.csv) · [Summary with missing assays](results/activity_summary.csv)**

For research visits, collect the primary sample before an exertional test, record recent exercise and timing, and specify in advance how to handle departures. The evidence does not define a safe waiting period. There was no acute exercise study in participants with SBMA in this comparison.

## The immediate prediction failed

[Kurgan et al.](https://doi.org/10.1038/s42255-026-01621-w) followed 25 healthy young men through 45 minutes of cycling and recovery. Of the four proteins with the strongest two-site SBMA increases, **zero of four** met the immediate increase rule. We had expected at least two. The answer stayed zero whether BH adjustment covered all 5,420 assays at that time or all 27,100 assay–time combinations. In a [separate study by Mi et al.](https://doi.org/10.1016/j.mcpro.2023.100601), none of three covered targets passed at peak treadmill exercise or one hour later. MYL3 lacked an exact name match in the treadmill table.

There are later signals. In the table below the reported changes are in pre-exercise standard deviation units. Entries are shown only where the recalculated pooled BH value is below .05. A blank means the contrast did not pass this rule. It does not establish recovery. The [complete table](results/activity.csv) gives raw P values, both adjustment conventions and the other 40-panel results.

| Marker | Immediate | 30 min | 1 h | 3 h | 24 h | SBMA group direction |
|---|---:|---:|---:|---:|---:|---|
| CSRP3 | | +0.38 | +0.41 | | | Higher |
| MYBPC1 | | | | +0.39 | | Higher |
| TTN and MYL3 | | | | | | Higher |
| EDA2R | | +0.33 | +0.40 | | | Higher |
| HSPB6 | | | +0.68 | +0.74 | | Higher |
| RGMA | +0.43 | | | | | Lower |
| CHCHD10 | +0.46 | | | | | Higher |

**A relevant surprise.** CHCHD10 also rose immediately in Kurgan’s separate 24-person, middle-aged crossover group during aerobic exercise (+0.86 study SD, reported adjusted P = .021 in tab f). The treadmill aptamer estimate was small and negative (−0.047 log₂, adjusted P = .516). CSRP3 rose at 30 minutes in all three crossover modes. Evidence strength depends on the model. For aerobic exercise its 30-minute coefficient is +.481 in both tables. The separate mode model gives SE .131, pooled recalculated BH .046 and time-specific BH .062. The joint model gives SE .161 and reported BH .262. These are analyses of the same people.

**ART3 challenges a simple story.** Both treadmill aptamers targeting Q13508 decreased at peak (−.142, −.153 log₂) and one hour (−.169, −.179), all four time-specific adjusted P values below .027. The peak changes are about 11–12% of the smaller absolute SBMA case–control shift on the respective log₂ scales. The young cycling study had an immediate *positive* estimate (+.361 SD) with BH .021 by time and .066 pooled. Differences in exertion, population, assay and measured protein forms could matter. Do not infer one universal kinetic effect.

## A repair for secondary users

In Kurgan Supplementary Table 2g, the time column gives **0h twice** and 24h once within every protein–mode combination. The 0 and 0.5 hour columns in sheet f are distinct. We independently solved the correspondence by comparing coefficients. Add the time coefficient in f to its mode interaction for H and S. Use the time coefficient alone for A. Every early coefficient in g matched exactly one of those alternatives within 10⁻¹¹.

* 16,248 rows were immediate and **16,248 were at 30 minutes**. Maximum absolute discrepancy was below 10⁻¹⁴. The closest wrong choice differed by more than 0.000006.
* The [time_key.py](time_key.py) reader writes a separate key for the archived 48,744 rows. It checks the file hash and all identities before creating a new CSV. No reassignment is made for 24 hours. At that time H and S generally differ between the two models, which may reflect missingness or refitting. The reported labels there are already clear.
* [Coefficient audit](results/replication_labels.csv). This finding concerns a downloadable label. It does not establish a timing problem in the original models.

## Limits and provenance

We used [Kurgan Supplementary Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13690580.1/42255_2026_1621_MOESM5_ESM.xlsx), sheets d–g, and [Fig. 3 source data](https://pmc-oa-opendata.s3.amazonaws.com/PMC13690580.1/42255_2026_1621_MOESM22_ESM.xlsx). Tab d contains 5,420 Olink IDs and 5,416 unique labels. GBP1 and MAP2K1 each have three IDs, outside this panel. There are 2,160 IDs and 2,156 labels with reported omnibus adjusted P below .05. We recomputed time-specific and pooled BH over the full contrast columns and kept all markers irrespective of omnibus significance. In f the supplied adjusted columns agree with time-specific BH. In g the pooled family includes all 48,744 contrasts. F and g are alternate estimates for the same cohort. Tab e covers mass-spectrometry measurements, examined separately. A contrast in a different compartment is not counted as plasma evidence.

Discovery measurements were standardized to each protein’s baseline distribution. Both example proteins in Fig. 3c have baseline variance 1. The separate variance components in Fig. 3b differ markedly from this and are defined from mixed models. They do not establish the raw baseline SD needed to reverse the transformation. We did not treat the coefficients as log₂ fold changes. [Scale check](results/scale_check.csv)

The [Mi workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10460691.1/mmc2.xlsx), Supplemental Table 1, contains 4,789 aptamers in 75 adults referred for testing. We checked 2 raised to each supplied beta against its fold column and reproduced both sets of BH values. We retained all exact gene-symbol matches and required every matching reagent to pass in the same direction. There were 23 rows for 19 of 40 labels. Reagents are not independent participants.

The cycling study lacks a resting comparison at those times and a direct measurement of fluid shifts. The treadmill participants were referred for stress testing. The SBMA assays, populations and collection procedures differ. No claim follows that recent exercise caused the case–control differences. See also the [previous muscular dystrophy exercise study comparison](../../20261218T014001Z/specificity/).
