# W01 | The largest first-swallow residues carried information

AI-assisted, preliminary · Human evidence · 18 December 2026 UTC

**Decision for swallowing studies.** Keep the largest initial residues, report them separately, and show what happens after any additional swallows. In one examination series, removing initial values over 50% removed a group with many laryngeal penetration labels. Yet 18 of 25 people with such a label fell **below or at** that threshold. A small amount in the throat cannot tell us how much remained in the mouth or passed into the esophagus.

## What changed

At 02:02:22 UTC I expected some airway entry even among participants with low initial or final pharyngeal residue. I planned to use a study threshold and otherwise 10%. After finding that the study threshold was as high as 50%, I retained 10% as a separate sensitivity question. The project had already identified discordance with self-reported symptoms and sensitivity to exclusions in leuprorelin trials. The additional calculation here recovers **who the exclusion removes by the paper's airway label**, at the aggregate level.

[Hashizume et al., 2017, Methods and Figure 5B–C, p. 3164](https://pmc.ncbi.nlm.nih.gov/articles/PMC5742386/#g005) compare the same initial-swallow measurement with and without values over 50%. The authors suggest the largest readings might reflect a failed first attempt. They also state that penetration was evaluated separately from residue and was the same across the scoring methods. Subtraction of the labeled group sizes gives the table below. This is a reconstruction assuming the groups are nested and the only exclusion is the stated one.

| Initial pharyngeal residue | Penetration positive | Negative | Positive share (Wilson 95%) |
|---|---:|---:|---:|
| All, Fig. 5B | 25 | 86 | 25/111 |
| At most 50%, Fig. 5C | 18 | 81 | 18.2% (11.8–26.9%) |
| Over 50%, calculated | 7 | 5 | 58.3% (32.0–80.7%) |

**02:03:29 UTC, arithmetic finalized 02:09:45.** The difference is 40.2 percentage points (Newcombe 95% interval 12.4–63.4) and the ratio is 3.21. A two-sided Fisher test gives nominal P = 0.0049. The over-50% group includes 7/25 of all positive labels (28%, Wilson 95% interval 14–48%). The comparison was selected after reading the figure. Intervals condition on the labels and usual independent-person sampling. Age, disease severity and referral could affect both measurements. The data do not establish that the extreme readings persist on another day, that penetration occurred during the first swallow itself, or that an intervention affects airway protection.

**Sampling.** Nagoya University Hospital, 2003–10, 111 people with SBMA. Standing lateral videofluoroscopy at 30 frames/s, two 3 mL doses of 40% w/v barium, at least 20 s after the initial swallow. Residue on a semiquantitative percentage scale was read for the first dose, after its initial swallow or after its swallowing sequence. Two evaluators were blinded to participants’ backgrounds. End-of-sequence scoring includes people who did not need another swallow. A new bolus is distinct from an extra swallow of the same one.

## The most important challenge is how borderline airway findings were counted

**02:07:27 UTC, post hoc.** The [Figure 2C histogram and Table 2, p. 3162](https://pmc.ncbi.nlm.nih.gov/articles/PMC5742386/#g002) look consistent with 86 people at a penetration–aspiration scale (PAS) score of 1 and **seven near 1.5**. The methods mention two raters, a mean score and absence at 1. The binary handling of a mean 1.5 needs confirmation. The approximate histogram reproduces the printed overall mean 1.3 and SD 0.8. This checks plausibility, not the exact assignments.

Suppose the 25 positives in Figure 5 are precisely scores above 1. If a stricter rule required a mean of at least 2, the result would depend on the location of those seven. With five of them in the high-residue group, the comparison becomes 2/12 versus 16/99, virtually equal. With six, it reverses. These are conditional possibilities. The histogram does not tell us which occurred.

[Banno et al., 2017, Tables 1–4 and supplementary VFSS methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5553229/#acn3425-tbl-0004) report 29/111 penetration observations and 19 of those 29 without subjective dysphagia, defined using an ALSFRS-R swallowing item. The same institution, dates, number and summary characteristics strongly suggest overlap with Hashizume. The supplement distinguishes two-dose qualitative observations from first-dose residue. Protocol or rater choices might account for discordant counts. Do not substitute 29 into the reconstruction, add the denominators, or infer a source error. [Gwak et al., 2021, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8440927/) grouped PAS 1–2 separately from 3–8 in a different Korean sample. Their residue categories refer to areas on an image. They cannot verify this bolus-percentage comparison.

## How little residue could coexist with an airway label?

**02:09:45 UTC, model sensitivity only.** The figure does not directly tabulate the 10% question. If bars and whiskers denote mean and one SD, very small residues must occur among some positives. The legend does not explicitly identify those whiskers. Without that assumption the 10% question stays open.

| Allowed error in each visually read mean and SD | Minimum of 25 positives below 10% initially | Minimum of 25 below 10% at sequence end |
|---|---:|---:|
| ±0.5 percentage points | 3 | 5 |
| ±1 point | 2 | 3 |
| ±2 points | 0 | 0 |

For a bounded score X from 0 to U and threshold t = 10, the polynomial (X−t)(X−U) is nonpositive from t to U and at most tU below t. Its average divided by tU therefore bounds the fraction below t from below. Given mean m and sample SD s, the average is (n−1)s²/n + (m−t)(m−U). Minimize over the assumed error ranges, multiply by n/(tU), round upward and truncate at zero. This is a deterministic bound under stated assumptions. The two columns need not involve the same people.

I inspected the [original PDF, p. 3164](https://pmc-oa-opendata.s3.amazonaws.com/PMC5742386.1/PMC5742386.1.pdf?md5=82372af23e5eb5b01a9cba837cb57847#page=6). On its 1772 × 563 image, y increases downwards, with 0 near row 499 and 50 near 142. For the positive group in 5C, top of bar and cap lie near rows 427 and 358 (m ≈ 10.0, s ≈ 9.7, n = 18, U = 50). For 5A they lie near 412 and 304 (m ≈ 12.2, s ≈ 15.2, n = 25, U = 55 per Table 2). The other seven initial values exceed 50 under the stated exclusion. Reading tolerances are judgment calls, not statistical confidence limits.

## What to test next

**Current impact 5/10.** Confidence is high for the conditional subtraction, moderate for the sample association under the paper’s labels and low for the 10% bounds outside their assumptions. **Potential 7/10** if a second cohort reproduces the pattern with adjudicated airway scores, repeat examinations and an independent patient outcome such as meal interruption. The immediate decision is to keep the full distribution visible in an endpoint audit. The contrast cannot establish benefit, aspiration, pneumonia risk or a screening rule.

The smallest useful release would count participants by initial residue (≤10, >10–50, >50), end-of-sequence residue (≤10 or >10) and airway status for the same bolus (neither rater, one rater, both, plus adjudicated PAS categories). Distinguish a second dose and report the number of extra swallows. Repeated days are needed to separate a recurrent impairment from one poorly initiated swallow.

Run `python3 swallow.py` (Python 3.10+). [Code with aggregate inputs](swallow.py) · [Expected output](swallow-results.txt) · [Esophageal extension](transit.md). All case numbers here are aggregate calculations from publications. No raw study records were used.

## 02:14:10 UTC source update | Earlier interpretation and overlap

The first pass flagged likely overlap between the two 111-person publications. [The 2017 Japanese regulatory review, printed p. 11, footnote 8](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=13) further describes an untreated cross-sectional swallowing series of 111 drawn from the phase 2 study (49), JASMITT-06DB (10), natural history (39) and other research (13). The matching description and measures make study overlap likely. Exact individual linkage to the journal analyses is unverified. The series cannot be relied on as independent trial validation.

That review, [printed pp. 12–13](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=14), already considers the stronger link between the inclusive measure and penetration. It also reports that in a blinded 06DB review, 28 of 170 had at least 50% left initially and only 5 of those 28 still reached that level after repeated swallows. The journal’s modified method excludes **greater than** 50%. The [review’s trial specification, p. 6, footnote 3](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=8), excludes **at least** 50% at baseline or follow-up. The numerical contribution above concerns the journal figure only. Neither calculation supplies the missing joint outcome of later clearance and airway entry.

## 02:32:08 UTC source update | Whiskers and threshold

The Japanese clinical overview **does** label the whiskers. See [G100, Figure 2.5.4-1, p. 27](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_G100_1.pdf#page=27) and [Figure 2.5.4-4, p. 31](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_G100_1.pdf#page=31). I inspected both captions. They describe means and standard deviations and trace the plots to Figure 5 of the in-press paper. This increases confidence in the interpretation of the whiskers. The visual reading tolerances and uncertainty about borderline airway scores remain.

The Japanese caption describes exclusion at **50% or higher**. The journal description says **over 50%**. The two figures have matching denominators and penetration counts. This preserves the 7/12 versus 18/99 comparison using the displayed groups while leaving the exact treatment of a score of 50 uncertain. Use the displayed split when reproducing these results. Resolve the coding before applying a new threshold.
