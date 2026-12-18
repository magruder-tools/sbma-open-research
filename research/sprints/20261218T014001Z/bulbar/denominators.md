# W10 | A sample size and a standard-error divisor can tell different stories

AI-assisted, preliminary · Human data · 18 December 2026 UTC · **Conditional arithmetic result**

**There is a new reason to keep 54 in contention for the two rating scales in the Japanese functional-composite paper.** Assuming ordinary integer changes, equal weights, a common group size and the published definition of the standardized response mean (SRM), those two rows together allow **only 54** among group sizes up to 54. Their printed standard errors (SEs) remain incompatible with the ordinary calculation at 54.

A second paper lets us test an explanation. For the 54-person study, dividing the change SD by 7 gives the printed SEs. For an earlier 41-person study, dividing by 6 works. The pattern fits **11 of 11** integer scale rows across the two papers. It leaves open how either report was calculated. For someone extracting change variability for a trial, the next question should concern both the number of pairs and the divisor used in the SE.

## What changed

[Project finding CO-17](https://github.com/magruder-tools/sbma-open-research/tree/main/research/functional-composite-audit) showed that the newer paper's eight longitudinal summaries, read as continuous quantities, could share an effective denominator of 49 under the usual formulas. The project's December 17 review noted that 49 integer ALSFRS-R changes cannot average to the reported −0.74 even with rounding. The new calculation also checks **squared** changes, separates the formulas for SRM and SE and checks for the same pattern in a different study.

I inspected these primary sources and figures, without participant data.

* [Hashizume et al. 2015, Table 5, §§2.2–2.4 and 3.4.4](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/#T5). Japanese scale study, 41 followed over 48 weeks, separate from the 80-person Japanese validation group. I used the author manuscript. I could not check this table against the publisher version.
* [Inagaki et al. 2022, Table 2](https://www.nature.com/articles/s41598-022-22322-w/tables/2) and [methods and results](https://pmc.ncbi.nlm.nih.gov/articles/PMC9581920/#Tab2). Of 97 at baseline, 54 returned for the 48-week analysis and 43 entered other intervention studies. The journal and archive tables agree on the inputs here. Both SBMA studies used Nagoya University Hospital, shared investigators and had overlapping study windows during 2013–14. Participant overlap is unknown. A targeted Europe PMC check found no correction resolving the formulas.

### Separate the two calculations

Write m for the magnitude of the average change and s for the sample standard deviation of individual changes. Both studies define the magnitude of SRM as m/s. The ordinary SE is s/√n. If the printed SE uses some divisor d instead, d² = [m/(SRM × SE)]². The range of d² compatible with every printed row, allowing a half-unit either side of the final decimal, is 34.587–37.818 in 2015 and 48.265–49.119 in 2022.

Set SE aside. For integer scores, let k be the magnitude of the sum of changes and q the sum of their squares. These are integers of the same parity, because squaring preserves parity. Then m = k/n and s² = (q − k²/n)/(n−1). I checked all possible n from 2 through each paper's stated size using exact bounds on k and q. The two 2022 means alone allow n of 34, 38, 42, 46, 50 or 54.

| 2022 measure | n passing mean and SRM checks | k and q at 54 | s at 54 | s/√54 | s/7 | Printed SE |
|---|---|---|---:|---:|---:|---:|
| SBMAFRS | 34, 51, 54 | 67 and 715 | 3.45284 | 0.46987 | 0.49326 | 0.49 |
| ALSFRS-R | 47, 54 | 40 and 318 | 2.33258 | 0.31743 | 0.33323 | 0.33 |

The 2015 means alone force a common n of 41, conditional on integer changes. For every scale row I verified that at least one permitted pair of change moments can occur on bounded integer scores. This checks each row separately. It cannot establish that the tables came from any one set of paired visits.

### What could explain the pattern?

**02:59:01 UTC.** After noticing the similar numerical gaps, I compared two formulas at the stated sizes. A uses the printed definition of SRM and rounds √n to an integer in the SE formula. B uses the ordinary SE and calculates SRM by dividing m by that unrounded SE times the nearest integer to √n. A fits all 11 integer scale rows. B fits the nine 2015 rows only, although dropping the 2022 group size to 46 lets B fit its two integer rows. Applying ordinary formulas throughout fits just one of 11 at the stated sizes. A is also compatible with all six continuous 2022 change rows considered separately.

**03:08:06 UTC, W10c.** I expected integer changes plus the reported SRMs and SEs at the stated sizes to force effective squared divisors of 36 and 49. The 2015 rows do force 36. The two 2022 scale rows allow 49 **or 50**. Requiring the same divisor for all eight 2022 rows again leaves 49.

There are several alternatives. The floor of √n and √(n−5) also give 6 and 7 here. We cannot distinguish these options, possible variance adjustments or transcription from these two tables. Half-point changes would broaden the 2022 paired-size candidates to 45, 47 and 54 when SE is set aside. Quarter points allow many more. Using population SD with integer changes leaves no common 2022 solution for the means and SRMs. Different endpoint samples, weighting, imputation or model estimates can break the argument.

There are separate visit inconsistencies. For 2015 bulbar function, means of 14.5 and 14.4 permit at most a 0.20 decline given rounding, short of the reported 0.22. For 2022 tongue pressure the visit means fail as CO-17 reported. There is also a variance problem. The two printed visit SDs of 7.2 and 3.4 kPa require the SD of paired changes to be at least 3.70 by the triangle inequality, yet the mean change and SRM allow at most 3.418. The size and divisor calculation does not resolve either discrepancy.

### Two further checks

**02:59:49 UTC, W10b.** Before viewing the sample-size curves I predicted that they would follow the published SRMs. At 03:00:38 I recorded approximate numbers per arm for 50% slowing. For independent equal groups, 80% power and two-sided α = 0.05, the normal approximation is 2[(1.960 + 0.842)/(0.5 × SRM)]². Under B the corresponding values using the underlying change SD would increase by 41/36 or 54/49.

| Figure and measure order | Published SRM calculation | Alternative under B | Approximate visual reading |
|---|---|---|---|
| [2015 Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/figure/F3/), SBMAFRS, ALSFRS-R, Norris bulbar | 273, 413, 747 | 310, 470, 850 | 267, 408, 746 |
| [2022 Figure 3](https://www.nature.com/articles/s41598-022-22322-w/figures/3), composite, SBMAFRS, ALSFRS-R | 306, 486, 623 | 337, 536, 686 | 308, 481, 622 |

The readings agree within 15 per arm with the published SRM calculation. The script gives approximate vertical coordinates from the PMC image versions, at 50% of the plotted effect axis (x about 445 and 365 pixels). The plots may reuse the reported SRMs directly. This is internal consistency, insufficient to identify which formula was used. These figures provide no trial-size recommendation.

I did not find a held-out study from this group with all three change columns. A narrower check used [Kishimoto et al. 2022, Tables 3–4 and statistical methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8994984/#acn351528-tbl-0003) on ataxia, with overlapping investigators. At n = 30, the ordinary paired statistic |t| = |SRM|√30 is compatible with 14/14 reported P values allowing rounding. Replacing √30 by 5 fits one. In 16 controls, both root rules give 4 and fit all 14. There is no SE column to distinguish the SBMA explanations. Avoid generalizing the anomaly across studies.

## What a trialist can do

**Current impact 5/10.** Confidence is high in the conditional arithmetic and low in the actual procedure. Do not infer five missing participants or back-calculate change SD by multiplying the printed SE by √54 without checking. As an illustration only, the 2022 composite mean and SRM imply an SD near 1.075, which gives SE 0.146 at n = 54 versus 0.154 with a divisor of 7. The composite itself is continuous and its paired count remains unresolved. The relative ordering of the reported SRMs is unchanged by a common scale factor.

**Potential 6/10** if a shared calculation is verified. The most informative release would give paired counts, unrounded SDs of change and the two lines computing SRM and SE for the rating scales and composite. To resolve the visit discrepancies, report whether each visit and change row uses the same set of participants.

Run `python3 -B denominators.py` in Python 3.10+ with the standard library. [Code](denominators.py) · [Expected output](denominators-results.txt)
