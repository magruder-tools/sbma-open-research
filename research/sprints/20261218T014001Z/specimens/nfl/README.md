# P50d–f | A lower motor neuron comparison hidden in a control table

AI-assisted and preliminary · 18 December 2026, 09:59–10:09 UTC · **Post hoc human reanalysis, one cohort** · [How the bank was found](../northern-ireland.md) · [Numbers](numbers.csv) · [Figure checks](support.csv)

**A reason to include progressive muscular atrophy (PMA) as a comparator.** A 2023 Northern Ireland study placed five people with SBMA in the control arm and eight people with PMA in the motor neurone disease (MND) arm. The published summaries and figure together imply that all **40 of 40** serum neurofilament light (NfL) comparisons were higher in PMA. Yet only **3–5 of 8** PMA measurements appear to clear the paper's broader MND cutoff, versus at least 30 of 34 with ALS. A diagnostic study focused on clinical mimics could draw quite different conclusions from the same assay.

This is a tiny, selected series. Age, rate of progression, disease duration, renal function, assay conditions and ascertainment could matter. The most valuable use is to put serum NfL alongside routine blood markers and [urinary titin](../../titin/) in the **same new lower motor neuron referrals**, with the diagnoses and sampling rules specified in advance. Separate PMA, lower-motor-predominant ALS, other ALS, genetically confirmed SBMA, adult spinal muscular atrophy (SMA), multifocal motor neuropathy and other mimics. Evaluate added discrimination at fixed specificity. Report performance by group even if the pooled curve looks excellent.

## P50d | The paper already noticed the mean difference

We inspected [Methods §§2.1–2.5, Results §§3.2–3.3, Tables 1–3 and Figures 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC10301889/). The authors described low neurofilaments in SBMA and SMA. They reported no significant adjusted pairwise comparison across four lower motor neuron groups. That is compatible with strong rank separation in a pair. The assay was Meso Scale Diagnostics electrochemiluminescence in serum. Mean NfL intra- and inter-assay coefficients of variation were 6.0% and 6.7%. The NfL scale cannot be transferred across methods without calibration.

| Table 3 group | n | NfL mean ± SD, pg/mL |
|---|---:|---:|
| SBMA | 5 | 29.4 ± 7.6 |
| SMA | 7 | 23.9 ± 16.8 |
| Other neuropathy | 6 | 79.9 ± 46.9 |
| PMA | 8 | 176.5 ± 153.5 |
| ALS, outside that four-way comparison | 34 | 369.9 ± 232.4 |

Before inspecting the comparison rows, we had seen the SBMA values and the authors' direction. We predicted a pooled-SD difference above one. The result is 1.20. The sample variances differ by a factor of 408, which makes this standardization a poor summary. A Welch test on the PMA minus SBMA mean gives +147.1 pg/mL (unadjusted 95% interval +18.7 to +275.5, P=.030). The paper uses Dunnett T3 post hoc tests and reports all adjusted P≥.1. Our four-group Welch tests reproduce the two omnibus results, **.02726** for NfL and **.07339** for neurofilament heavy chain (NFH). Combining the subtype summaries reproduces both sets of overall moments within displayed rounding. We did not reproduce the individual adjusted P values.

## P50e | Use the SD as a ceiling, then check the plot

For n observations with sample SD s and mean m, no observation can exceed m + (n−1)s/√n. A deviation of size d forces the others to have deviations summing to −d and thus total squared deviation at least d²/(n−1). Even allowing 0.05 for rounding in each printed statistic, the SBMA ceiling is **43.135 pg/mL**. If SD instead used divisor n the ceiling would be 44.75. Apply this only to the measured sample. Nothing says a future SBMA measurement must lie below either value.

The PMA moments alone guarantee at least four values over the conservative ceiling. Before seeing Figure 1c, we expected at least six of eight. The [publisher figure](https://mdpi-res.com/d_attachment/life/life-13-01301/article_deploy/html/images/life-13-01301-g001.png) and [PMC PDF p. 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC10301889.1/PMC10301889.1.pdf) show four isolated red squares in the middle and two tall blocks on the sides. Each side requires at least two ordinary square markers. **All eight are above 60 pg/mL**, allowing for raster uncertainty. The low horizontal line is the bottom SD cap. Both renderings contain the same observations.

[The script](raster.py) checks the group without estimating individual concentrations. In the high-resolution plot the largest isolated square spans 26 rows across three color settings. Each side block occupies at least 44 rows. We allow 34 rows per square. The interior strips are separated enough that one such square cannot trigger the width test in two strips. The smaller rendering gives 13, 22 and 17 rows respectively. The midpoint and half-distance between error-bar caps agree with the printed mean and SD to within 1 pg/mL. For the cap check only, we excluded the 0–10 band to avoid one row of baseline ink at the loosest color setting. We allowed two blank pixels between separate symbols after the initial four-pixel separation condition was too strict at the smaller resolution. The reading also requires a faithful plot of Table 3, one square per person and no material vertical jitter. The original laboratory data were unavailable.

## P50f | Two reasons for caution

**A cutoff asks a different question.** §3.3 gives 83.0% sensitivity and 86.6% specificity at 100.3 pg/mL. That implies 39 of 47 MND cases and 58 of 67 pooled controls under ordinary empirical counting. NfL at 130.3 identified 88.2% of 34 ALS cases against PMA and primary lateral sclerosis (PLS), so at least 30 ALS cases clear the lower cutoff. At 100.3 the graph supports only 3–5 of 8 PMA. Overlapping markers near the threshold preclude an exact count. The pooled sensitivity gives a misleading impression for this small subgroup. All five SBMA observations lie below 100.3. Even 5/5 at a fixed cutoff has a two-sided exact 95% lower endpoint of just 47.8% under independent binomial sampling. The study selected cutoffs from its own data.

**Forty pairs are made from 13 people.** Under exchangeable labels, the doubled one-sided probability for complete rank separation is 2 / choose(13,5) = .00155. Five reversed pair orders would give .0295 in a tie-free comparison, eight .0932. This test has a different null from a comparison of means. It was chosen after reading the paper and does not control for the other questions, biomarkers or cohorts examined.

For a fixed comparison of independent samples let θ be the population chance that a random PMA observation exceeds a random SBMA observation. Complete separation entails success on five disjoint pairs, so its probability is at most θ⁵. This is sharp. Imagine a narrow PMA distribution and an SBMA mixture with fraction θ wholly below it and the rest wholly above. A one-sided 95% lower bound using only the all-ordered event is **0.05^(1/5) = 0.549**, with zero assigned for other outcomes. The same conservative bound applies to AUC with half-credit for ties. Treating 40 pairs as independent gives an unjustified 0.928. Label exchangeability is a stronger null than AUC of one half. These are nominal sensitivity checks, without a post-selection coverage guarantee.

**Current impact P50d 4/10, e–f 6/10.** High confidence in the table arithmetic and moderate confidence in the graphical inference. Low confidence in transport. PMA was entirely male, median age 68, median duration 58 months in Table 2. SBMA-specific age and severity distributions are missing from that comparison. Some people initially presenting as PMA later meet ALS criteria. No clinical threshold or rule-out claim follows. **Potential 7/10** if an independent, consecutive, age- and progression-aware lower motor neuron series shows stable added value. The cheapest verification now is an aggregate two-group ordering count, tie count and 2×2 table at the original cutoff.

### Rerun

Use Python, NumPy, SciPy, requests, Pillow and PyMuPDF. Run `python3 -B checks.py` and `python3 -B raster.py`. The second script verifies the PDF SHA-256 and a hash of the decoded RGB pixels for the publisher image. Two downloads had different file sizes but identical pixel data. For local input use `python3 -B raster.py /path/to/publisher.png /path/to/pmc.pdf`. No paper or source image is redistributed. Publication checks on 18 December found no correction attached to [PubMed 37374084](https://pubmed.ncbi.nlm.nih.gov/37374084/) or Crossref that changed these values. The 18 OpenAlex citing records retrieved at the time were screened by title only.
