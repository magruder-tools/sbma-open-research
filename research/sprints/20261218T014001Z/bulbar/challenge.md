# W07 | A low residue reading can come with extra swallows

AI-assisted, preliminary · Human screening observations · 18 December 2026 UTC

**At least 20 of 84 men** in one Japanese trial had both a low initial pharyngeal residue reading (at most 10%) and a recorded swallow count above one for the 10 mL test, under ordinary quartile conventions. A low percentage in the throat can leave out the work of getting through a mouthful. The study did not establish how many people found those extra swallows difficult or whether they were helpful.

**Decision.** In an analysis of existing swallow videos, preserve the count per bolus alongside the first and final readings. Record dose size and texture and judge airway entry separately. For the next validation, test whether the count explains meal duration or stopping to clear a mouthful beyond the residue score. These data give no reason to recommend any particular bolus size to a patient.

## The same people, two challenges

The [Japanese JASMITT-11DB trial report, K106, Table 2.7.6.2-4, printed pp. 61–62](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=25) reports all 84 previously untreated participants in its full analysis set at screening, 42 per future arm. The comparison precedes drug exposure. It is **not** a treatment contrast. I read both pages directly and checked the residue numbers in [K100, Table 2.7.3.3-6, p. 32](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=51), another summary of the same people.

| Screening measurement, mean unless stated | Single small administration | 10 mL |
|---|---:|---:|
| Pharyngeal percentage after the initial swallow | 11.96 | 7.55 |
| Percentage after the sequence of swallows | 9.17 | 5.00 |
| Swallow count per administration, median | 1 | 2 |
| Swallow count per administration, mean | 1.4 | 1.7 |
| Penetration–aspiration scale, mean | 1.1 | 1.3 |

The [regulatory review, A100, p. 6, footnote 3](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=8) describes the standard 3 mL test using 40% w/v barium. K106 distinguishes a single administration (1回法), a three-administration method (3回法) and 10 mL. These differ from **multiple swallows within one administration**. The trial schedule [K106, p. 57, footnote 4](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=21) specifies screening and central assessment. I could not confirm the order, washout, rater averaging, exact scoring frame or 10 mL concentration from these tables. Treat volume, prior exposure, practice, fatigue and scoring as competing explanations.

[Trial eligibility, K106, pp. 53–54](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=17) included men aged 30 to under 70 able to stand for six minutes without personal assistance. Those without evidence of dysphagia on any of three screening assessments were excluded. No disease-wide rate follows from this sample. Baseline strata are defined by future allocation, not independent replications.

## What is forced by the published summaries?

**02:17 UTC, exploratory calculation after seeing the table.** At 10 mL the upper quartile for initial residue was 10.00%, and the median count was 2.0. Standard quartile conventions put at least 63 of 84 at or below 10% and at least 42 above one swallow. Allowing one fewer low reading gives a conservative intersection of **62 + 42 − 84 = 20**, or about 24% of those measured. This is a lower bound in this sample, not an estimate of a population percentage. The 10% threshold was chosen before reviewing the clinical studies in [W01](swallow.md), not established as a normal value. If the score is continuous and rounded to two decimals, read the threshold as up to 10.005%.

* The end-of-sequence upper quartile was 5.00%, so at least 20 also combined an end reading no higher than about 5% with a count above one. The two lower bounds may involve different people.
* [K100, Table 2.7.3.3-7, p. 33](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K100_1.pdf#page=52) counts 68 of 84 within ten years of weakness onset. Even assigning all 16 others to the first intersection leaves at least four among those 68.
* A second calculation assumes integer counts with ordinary sample standard deviations (SDs). Enumerating every aggregate histogram consistent with reported extrema, medians, rounded means and SDs gives **27–30** participants with more than one swallow for the single small test and **46** at 10 mL. That would imply at least 16 switching to a count above one, and at least 24 in each low-residue intersection. Dropping the pooled consistency constraint leaves the same count ranges. A separate enumeration using integer compositions reproduced all feasible integer histograms. The 20-person bound does not require this reconstruction.

A small throat residue can occur because material is held in the mouth. Extra swallows can be a normal adjustment to size. Different measurements cannot be read as competing estimates of a single deficit.

## A separate airway signal

**02:15 UTC, exploratory.** In one of the two 42-person groups, those later assigned placebo, every single-administration penetration–aspiration scale (PAS) score was printed as 1. For those same 42 at 10 mL, mean 1.3, SD 0.64 and range 1–3 require **at least six scores above 1, including at least four above 2** if the stated endpoints of the scale range are exact. With a maximum rounded from up to 3.5 the latter bound weakens to two. Neither score threshold demonstrates aspiration or predicts pneumonia. The subgroup was noticed because the initial scores were uniform. Do not extrapolate its rate.

For a grid-free check, let Y = PAS − 1 with mean d between 0.25 and 0.35 and sample SD s between 0.635 and 0.645. The number of positive Y values is at least (42d)² / (41s² + 42d²) by Cauchy–Schwarz. For Y in [0,2], the sum of Y² − Y is at most twice the number above 1. Its lower bound is 41 × 0.635² + 42 × (0.35² − 0.35). Round each count up. The three-administration score, mean 1.1 and SD 0.23, likewise forces at least two above 1 in this subgroup. Repetition alone could expose airway entry. These observations cannot isolate a volume effect.

**Scoring sensitivity.** Across all 84, if PAS was integer-valued, the summaries imply 5 above 1 on the small test and 16–19 at 10 mL. With half-points allowed the corresponding ranges widen to 5–7 and 14–22. These are outer ranges from selected summary constraints. The largest nominal two-sided exact McNemar P across admissible margins and maximal discordance goes from 0.027 to 0.189. For integer swallow counts the corresponding value is 0.085. No paired significance claim survives the uncertainty about scoring and exploratory comparisons.

## Why the percentage alone can mislead

**02:12–02:13 UTC.** The 10 mL result first emerged while testing a prediction about the initial minus final gap. The percentage remaining fell across challenges even as counts rose. This is descriptive. Under a **linear dose-fraction assumption** alone, multiplying by nominal administered volume reverses the direction. The initial readings translate to 0.36 and 0.76 mL-equivalent, and the final readings to 0.28 and 0.50. This calculation illustrates a denominator problem. Actual volumes were not measured and visual percentage scores may not scale linearly. [Hashizume et al., Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5742386/) define their comparable 3 mL score relative to the full bolus.

For the raw percentage differences the widest nominal paired 95% intervals are −9.75 to +0.93 points initially and −8.13 to −0.21 at the end of the sequence. These use 83 degrees of freedom and allow any within-person correlation by adding marginal SDs. They ignore selection and systematic scoring error. Exact paired uncertainty needs the covariance. The count and quartile bounds above require no normal approximation.

**Forecast check.** At 02:12:55 UTC, after K106 and before reading [Banno et al., 2017, supplementary Tables S5–S6](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-sup-0001), I expected a lower percentage at both stages, more swallows and higher volume-equivalent values on the larger dose. The 20-person substudy **disagreed initially** (11.4% on first 3 mL versus 18.5% on 10 mL), agreed at sequence end (8.7% versus 6.8%) and had more swallows (1.5 versus 2.0). Volume-equivalent values rose at both stages under the same assumption. The first three small challenges differed (11.4%, 22.3%, 17.6% initially). The protocol included water and saliva swallows between challenges. The summary does not show separate results by test day. Cohort overlap is unresolved.

**W07b, 02:18:41 UTC.** A second attempt sought matched liquid sizes in [Kang et al., 2021, Table 2](https://link.springer.com/article/10.1007/s00415-021-10503-y/tables/2). I expected more anatomical residue on the larger liquid dose if the same texture and an area measure were available. The public table compares 3 mL liquid with 9 mL yogurt. Texture changed, so this test could not be run. I inspected the abstract and table, not the full paywalled methods.

## What would change the judgment?

**Current impact 6/10.** Confidence is high in the conservative quartile bound if the measurements refer to the same 10 mL test, moderate for the integer reconstruction and low for a causal interpretation of size. The failed initial-percentage forecast and uncertain rater rules cap the score. **Potential 7/10** if independent, order-balanced observations show a reproducible additional link between counts and patient-reported eating difficulty. The failed Korean match has current impact **1/10** and potential **3/10** as a protocol lead only.

The best next analysis is to recover a cross-tabulation from existing recordings by bolus, sequence position and rater. Cross initial and final pharyngeal percentage with oral residue, count, PAS and a concurrent patient outcome. Compare predictive error for the patient measure with and without count in a separate cohort. Abandon the proposed count as an additional outcome if the gain disappears with order, texture or oral retention accounted for.

Run `python3 challenge.py` (Python 3.10+). [Code with aggregate inputs](challenge.py) · [Expected aggregate output](challenge-results.txt). No study videos or participant records were obtained.
