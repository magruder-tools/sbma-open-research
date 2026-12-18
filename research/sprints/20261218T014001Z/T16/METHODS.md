# T16 · Sources, checks and limitations

Secondary analysis, 18 December 2026 UTC. [Main interpretation](README.md)

## Locate the primary numbers

[06DB](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=48) is the randomized, blinded JASMITT trial. [07OP](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K107_1.pdf#page=41) is the extension. These are public Japanese sponsor summaries hosted by PMDA. Table readings below were checked visually on rendered pages. OCR served as a locator.

| Document | Printed pages, PDF indices | Source content |
|---|---|---|
| K105 | 10 and 11, PDF 34–35 | 2.7.6.1-2 and flow diagram. Schedule and disposition. |
| K105 | 21 and 24, PDF 45 and 48 | Motor results text. Table 2.7.6.1-16 cites study report Table 11.4-12. End of dosing, including early termination, compared with the original baseline. |
| K107 | 105–108, PDF 14–17 | 2.7.6.3-1 and -2. Design, eligibility, timing and disposition. 196 of 199 original treated participants entered, 98 per sequence. Twelve discontinued treatment. Of the 184 who finished dosing, three discontinued observation or examinations. |
| K107 | 131–132, PDF 40–41 | Text reports 90% intervals for the walk and changes in increments. Table 2.7.6.3-19 cites study report Table 11.4-15. Pairs at 144 weeks and the 06DB baseline, with 88 per sequence for each measure. |

The Japanese terms 検査開始時, 検査終了時 and 検査前後の変化量 distinguish the test start, test end and end minus start. Each 変化量 row indicates change from the original treatment baseline. The dossier calls the item 疲労 (Borg Scale). Half-point values occur. I use the reported numbers additively as the dossier does. I do not assume a specific questionnaire edition, a meaningful-change threshold or comparable physiological units across measures.

* [Katsuno et al., Lancet Neurology, 2010, PMID 20691641](https://pubmed.ncbi.nlm.nih.gov/20691641/), Methods and Findings, verifies the design, swallowing primary outcome, and the 204 randomized and 199 treated. This is the same blinded cohort.
* [Alqahtani et al., PMID 39140081](https://pubmed.ncbi.nlm.nih.gov/39140081/), abstract Methods and Results, supplies the cross-sectional symptom context.
* [Zanovello et al., PMID 43032904](https://pubmed.ncbi.nlm.nih.gov/43032904/), abstract Methods and Results, reports 168 patients across 703 visits, 141 with both total and minute distances initially. Decline −16.84 m/year (95% CI −20.20 to −13.48) and increase in fatigability index +1.61%/year. The physiological and questionnaire results cannot be paired across studies.

## Reproduce

Run `python3 reproduce.py` with Python 3.10+, NumPy and SciPy from the folder containing [measurements.csv](measurements.csv), [reproduce.py](reproduce.py) and [overlap.py](overlap.py). All inputs are table summaries. The scripts read no individual records and write only aggregate results. The independent quick check `python3 verify.py` reads the source inputs and generated outputs. PDF SHA-256 values appear in [source_sha256.txt](source_sha256.txt).

A denotes leuprorelin from the beginning, P placebo then leuprorelin. End and 144 denote blinded end and actual week-144 pairs. Means and change SDs were taken from their corresponding table rows. Slight arithmetic differences occur because each row is rounded separately. For example, the placebo postwalk change at 144 is printed +0.80 despite the rounded endpoints differing by 0.79. I retain the change row. The pulse-pre denominator at blinded end differs from pulse-post and pulse-increment in the placebo arm. I avoid imputing missing values or reconstructing a paired pulse contrast from those rows.

### Uncertainty on changes

* [pooled.csv](pooled.csv) gives an equal-weight average of two independent sequence means. Standard error is half the square root of the sum of the two change variances divided by their corresponding sample sizes. The reference t quantile uses the smaller within-arm degrees of freedom. This is a conservative approximation with independent participants and no site adjustment. No cross-visit independence is assumed.
* [contrast.csv](contrast.csv) treats the same people as supplying all three Borg rows within an arm. Let A and B be mean longitudinal changes in prewalk and postwalk ratings, with I = B − A. Recover Cov(A,B) = [Var(A) + Var(B) − Var(I)] / 2. The contrast between the two contributions is 2A − B. Test A − θB across candidate θ to obtain Fieller limits. At blinded end the observed prewalk share is 86% [51%, 141%], with contribution difference 0.49 [0.02, 0.96]. At 144 weeks the difference is 0.445 [−0.089, 0.979]. These are exploratory and correlated across horizons. If the three measurement sets differ, retain the individual marginal changes and drop this paired interpretation.
* [sequence.csv](sequence.csv) checks baseline imbalance. For each endpoint, within-arm baseline-to-change covariance follows from half of final variance minus baseline variance minus change variance, with the factor of one half applying to the whole difference. Pool within-arm sums of products to fit change on baseline and group with a common slope. Model intervals assume homoskedastic linear errors. At blinded end a prewalk pulse difference of +4.4 beats/min in raw changes (reported p=.002) becomes +3.56 [1.04, 6.07] after adjustment. The sponsor considered the raw contrast clinically unimportant. No corresponding adjusted difference was clear for walk, absolute Borg, pulse after walking or either increment. The 144-week prewalk pulse contrast is +0.02 [−2.87, 2.91]. Later observations compare treatment sequences in selected completers, with no placebo-only arm. Many outcomes were examined.

### Count bounds and selection

[quartiles.csv](quartiles.csv) uses only order information. Under the conventional empirical median and quartile definitions with n=88, at least 44 are at or above the median and at least 66 at or below the third quartile. Two such events among U people must overlap in at least max(0,110 − U). Here U=88 if pairs coincide, 98 for the extension pool, or 100 and 99 in the original study populations. For those last denominators the minima are 10 and 11. No pairing assumption is needed beyond a shared universe and at most one entry per person per measurement.

[subsets.csv](subsets.csv) compares the 144-week paired sample with the earlier full treated sample for each outcome. If N people have earlier change mean μ and sample SD s, the earlier mean among any n of those N differs from μ by at most

```
s × sqrt[(N−1)(N−n)/(N n)].
```

This follows from the between-group sum of squares never exceeding the total. Insert n=88 and N=100 or 99. Increase the SD by half the last printed unit and widen both means for rounding. Subtracting any allowed earlier subset mean from the 144-week mean gives the Cauchy columns. These are sample bounds, **not** confidence intervals. They require the same 06DB baseline definitions and the 144-week sets to be subsets of the respective earlier paired sets. Earlier n matches the entire treated group for Borg and distance. If the earlier or later walk or zero-distance coding changed, the bounds need rechecking.

[overlap.csv](overlap.csv) and the optional grid columns in subsets.csv add constraints. The grids assume changes in whole metres or half Borg points and SDs with denominator n−1. A linear program uses nonnegative frequency weights with reported count, mean, second moment, extrema, and conservative quartile inequalities. For joint Borg calculations it allows all grid values of pre and post changes consistent with the increment range, enforcing all three sets of constraints. For subset calculations it splits frequencies into the 88 later observed and their complement. Ranges include outward rounding of the reported means and SDs. Only outer bounds result. Relaxing frequency integrality and omitting some measurement constraints can make the bounds loose. A zero lower bound cannot prove that zero is attainable.

Under these grid and common-set assumptions, the postwalk and within-walk increases must coincide for at least 4 and 8 people per arm, short of a guaranteed 10%. Prewalk and postwalk rises must coincide for at least 3 and 2. For a joint one-point postwalk rise and at least 37 m lost, marginal bounds give no positive overlap guarantee. A 25 m threshold has a guarantee only in the P sequence. Neither threshold defines clinical importance here.

### Self-pacing, denominators and a specificity check

Let E denote mean within-walk increase in Borg or pulse and M mean metres walked. For baseline and week 144, [ratio.csv](ratio.csv) reports 100 E/M and the relative change between visits. Zero distances do not prevent ratios of group means. For each variable X, obtain the covariance of the paired endpoints from the variance of change. For the log ratio of final to baseline means, the delta variance uses weights −1/X₀ and 1/X₁. Add the two log standard errors within arm for worst-case cross-measure covariance, then combine independent arms in quadrature with the weights for the pooled means. These are first-order intervals. [specificity.csv](specificity.csv) cancels distance in the ratio of the two growth factors and varies the unknown correlation of the two log-change contributions. The interval contains 1 for correlations from −1 through +0.9 in the grid. At the extreme +1 it excludes 1. The log shares attributed to the distance term are arithmetic decompositions.

[scaling.csv](scaling.csv) asks how much the mean change in increment exceeds k times the mean change in distance for fixed, illustrative positive k. Within arm the paired SD for that contrast cannot exceed SD(ΔE) + k SD(ΔM). The same bound on standard errors works when the samples differ. For 1 Borg point per 100 m, excess is +0.681, with lower nominal 95% endpoint +0.212 after allowing for rounding. The pulse excess at 5 beats/min per 100 m has a lower endpoint of +0.054 but crosses zero using a two-test adjustment or 4.5 instead of 5. The arbitrary slopes are sensitivity analyses.

[sufficient.csv](sufficient.csv) checks a direction without treating a baseline ratio as fixed. For mean distances above zero, if E₀ − kM₀ > 0, ΔE − kΔM > 0 and −ΔM > 0, then E₁/M₁ > E₀/M₀. At k=0.006 the three nominal lower endpoints for Borg are positive. At the pulse comparison k=0.05 the first fails. For a fixed test of this conjunction, at least one component null must be true when the conjunction is false. The screen evolved after inspection and has no confirmatory status. Greater ratios per metre can arise merely from maintaining a similar effort for less distance.

## Analysis sequence

All times UTC on 18 December 2026. The forecasts were internal research notes, not a preregistration. Local table means and quartiles were already visible.

| Time | Prediction or question before the named calculation | Result |
|---|---|---|
| 03:21:33 | Prewalk rise precise, fraction above half uncertain. At least a quarter jointly worse with common pairs. Probe 25 m, 37 m and two fixed scaling slopes. | Broadly supported, with a dependence on pair identity and pulse benchmark. |
| 03:27:18 | At least 10% simultaneous post and increment rises, potentially disjoint pre and post increases with relaxed moments. Continued distance loss forced by attrition bounds, continued fatigue increase unresolved. | Neither predicted overlap result held. The trajectory bounds behaved as expected. |
| 03:30:01 | Baseline adjustment would attenuate the known pulse contrast, perhaps removing nominal significance. | Attenuated but still nominally positive. |
| 03:31:41 | Relative group-mean Borg ratio increase above 20%, positive direction by two methods, weaker pulse sufficiency test. | Supported. |
| 03:32:12 | Distance should account for about three quarters of log Borg growth. Relative Borg versus pulse growth uncertain. | Supported except under extremely high positive error correlation. |

The central finding concerns timing of symptom measurement. It needs replication under matched conditions. The technical side analyses should not be used to select a winning endpoint after the fact.
