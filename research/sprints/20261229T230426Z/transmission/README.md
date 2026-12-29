# Which muscle changes the answer?

**Finding.** Two SBMA studies report larger falls in the electrical response to repeated stimulation near the shoulder than in the hand. The large difference survives the unknown patient matching in the newer study. Some mechanistic interpretations are much less secure. The older study's apparent link between low starting voltage and a larger percentage loss can arise from division by the starting voltage itself.

**Research decision.** Keep a shoulder and hand comparison when assessing existing recordings. Keep both shoulder results if available. Record first and later raw amplitudes, plus the percentage. The evidence does not establish a diagnostic rule, that transmission failure causes fatigue or that altering this response improves daily life. This is a secondary analysis of published aggregate evidence.

* [Why changing units matters, including an exact numerical counterexample](scale.md)
* [A counterexample in ALS and why the sign matters](comparison.md) · [Local aggregate summary code](response_summary.py)
* [Methods, limitations and replay instructions](methods.md) · [source versions](sources.tsv)
* [Early expectations](plan.md) · [follow-up predictions](amplitude-plan.md) · [project index](../README.md)

## How large must the within-person difference be?

[Tachiyama et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13325735/) studied 40 patients in a retrospective series. They measured the drop in peak-to-peak compound muscle action potential (CMAP) from the first to the fourth response at 3 Hz. A positive response here means a drop **strictly greater** than the specified percent. Muscle totals differ. The paper describes a regional pattern and uses Kruskal–Wallis and Steel–Dwass tests of magnitudes. Those comparisons do not model repeated observations on the same person. We asked how much could be established by comparing pairs directly.

| At >5% | Tested | Positive | At >10% |
|---|---:|---:|---:|
| Deltoid | 35 | 30 | 22 |
| Upper trapezius | 37 | 26 | 21 |
| Hand, abductor digiti minimi (ADM) | 32 | 8 | 2 |
| Hand, abductor pollicis brevis (APB) | 35 | 13 | 5 |

**Example using only the muscle counts.** At most eight of the 30 deltoid positives could fall outside the 32 people with ADM measurements. That leaves at least 22 positives in the paired group, of whom at most eight could also be positive at the ADM. Thus at least **14 people were positive at the deltoid and negative at the ADM**. There are at least 27 and at most 32 pairs. At the smallest overlap, 14/27 is 51.9%. Each additional paired person raises the minimum numerator by one because the deltoid has only five negatives. A majority is guaranteed at this threshold. Even the net difference between the discordant directions must be at least 14 people.

| Comparison | Paired | Minimum net positives in first muscle, >5% / >10% | Largest two-sided paired P, >5% / >10% |
|---|---:|---:|---:|
| Deltoid vs ADM | 27–32 | 14 / 12 | .0067 / .0042 |
| Deltoid vs APB | 30–35 | 12 / 12 | .017 / .017 |
| Trapezius vs ADM | 29–32 | 10 / 11 | .076 / .0074 |
| Trapezius vs APB | 32–35 | 8 / 11 | .201 / .027 |

Values in the last column are rounded up. These nominal McNemar calculations condition on discordant pairs, assume independent patients and equal probabilities of the two directions under the null. They do not correct for selection, clustering, other comparisons or protocol effects. The integer bounds require none of those statistical assumptions. Details in [all pairwise bounds](results/paired_extremes.csv). A majority in the deltoid versus APB comparison was expected but is **not** guaranteed.

## Can one shoulder measurement replace the other?

Fig. 2's inset gives 35 positive and 2 negative proximal results, and 15 positive and 20 negative distal results. If each region includes everyone examined in either constituent muscle and counts any positive, all 35 with deltoid results also have trapezius results. At >5%, the two shoulder measurements overlap in 30 + 26 − 35 = **21 positives**. The entire set of possibilities for those 35 paired people is small.

| Deltoid only | Trapezius only | Both | Neither |
|---:|---:|---:|---:|
| 9 | 3 | 21 | 2 |
| 9 | 4 | 21 | 1 |
| 9 | 5 | 21 | 0 |

Both muscles contribute observations the other would miss, even though the evidence for a higher positivity rate in one versus the other is inconclusive (paired P .146 to .424). The five trapezius positives outside the 21 may include two people without deltoid measurements. Only **three to five** are additional positives in a direct comparison. The number falls to **zero to five** if we retain the positive total and relax the assumption about who was tested. At >10%, even with nesting, the ranges widen to 1–14 for deltoid only and 0–13 for trapezius only. See [compatible tables](results/panel_solutions.csv).

## Are the 13 patients without genetic testing driving it?

The authors report genetic testing for 27 of 40 and describe clinical criteria for the others. The individual memberships are unavailable. We [removed every possible mixture of up to 13 people at selected sizes](results/subset.csv), allowing them to be concentrated in the group most favorable to the finding.

* At >5%, at least one more deltoid than ADM positive remains among the pairs in **any** group of 27. For the regional analysis requiring at least one observation in each region, the excess of shoulder positives is at least two. The lower bounds are small and a significant paired result is no longer assured.
* When all four limb measurements are required, the regional excess for the full series is at least ten, with nominal paired P at most .013. Requiring both all four measurements and genetic testing leaves the direction uncertain. The conservative lower bound is −2.
* The tests were done in a selected series across multiple institutions. The largest institution contributed 18 people. The bounds do not remove a possible site effect or establish the response frequency in the wider SBMA population.

## A second clinical series

[Kim et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3543907/) examined 15 of 41 genetically confirmed patients selected for relevant symptoms. They used the fifth response. In [Table 1's 14 available trapezius–hand pairs](results/historical_pairs.csv) the signed fall is greater at the trapezius in 12 and smaller in two, with a median paired difference of 10.25 percentage points. At >10%, eight are positive only at the trapezius and zero only at the hand. At >5% this changes to five versus one. The hand measurement is called ADQ in this study. Counting its printed values gives one >10%, while the prose says two. The next highest is 9.9%. We used the table and retained the discrepancy. Family clustering and symptom selection limit inference. We did not pool the series.

**What could change this conclusion?** A description of how sites chose muscles, especially the two regional denominators, would settle whether both shoulder tests truly add positive findings. A small aggregate release with denominators, paired counts, same-person voltage changes, repeatability and an independent functional measure could distinguish a useful clinical signal from a reproducible physiological difference with limited clinical relevance.
