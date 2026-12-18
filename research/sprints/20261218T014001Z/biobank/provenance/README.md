# G11 · What does the comparison of male AR calls verify?

AI-assisted exploratory audit, 18 December 2026 UTC. [Sulkava et al.](https://doi.org/10.1016/j.neurot.2026.e01129) Figure 1, published online 2 December 2026, shows similar AR estimates from two genome studies at a threshold of 38. **Both published male rows reproduce with ordinary Wilson intervals.** Agreement on this chart does not validate the exome calls, establish identical repeat units or measure penetrance.

| Figure 1 source | Threshold | Displayed “1 in” denominator (95% interval) | What can be checked |
|---|---:|---:|---|
| [Tang](https://doi.org/10.1016/j.ajhg.2017.09.013) | 36 | 8,784 (1,551–49,761) | Table 1 gives one at-risk family. Footnote a identifies 8,784 as independent families plus unrelated individuals across the study, without a male-specific denominator. |
| [Gardiner](https://doi.org/10.1001/jamaneurol.2019.0423) | 36 | 6,236 (1,101–13,709) | The interval is inconsistent with the stated ordinary Wilson method. The check uses the review’s displayed numbers. We could not independently recover the primary Table 1 and do not attribute the discrepancy to it. |
| [Ibañez](https://doi.org/10.1038/s41591-024-03190-5) | 38 | 2,561 (1,497–4,381) | Figure 2 and Table S7 D29/F29 give 13/33,290. |
| [Pounraja](https://doi.org/10.1038/s41586-026-10345-6) | 38 | 2,525 (2,026–3,146) | Table S2 gives 79/199,473 in the male genome row. Classification language is ambiguous as discussed in G02. |

## A test that does not need the sample size

Write D = 1/p for the observed proportion p. Let A and B be the smaller and larger reciprocal endpoints. An ordinary Wilson endpoint q satisfies n(p−q)² = z²q(1−q). Substitute r = 1/q to obtain n(pr−1)² = z²(r−1). Evaluating this quadratic at r = 1 and dividing by its leading coefficient gives

**(A−1)(B−1) = (D−1)².**

This necessary condition holds for any sample size and confidence level with no continuity correction. Allowing every printed number to be rounded to the nearest integer, the Gardiner AR pair D = 6,236 and A = 1,101 implies an unrounded B between **35,320.39 and 35,363.86**. If this is a single event among 6,236 and z = 1.96, B is 35,326.74. The 13,709 printed in the review cannot be obtained that way.

A manual transcription checked against OCR covers all 43 rows with finite endpoints. **41 pass** this necessary condition. Both failures persist with a full unit of tolerance in every number. The second is biallelic RFC1, shown in the review as 712 (555–993). Ibañez Figure 2 already gives 712.3 (555.3–993). Its Table S8 D23 and G23 yield 48/34,189, giving a Wilson reciprocal interval of 537.4–944.1. This additional discrepancy does not affect the male AR check. Zero-event rows with one-sided intervals are outside the test. A plotting or transcription error or a different interval method could explain a mismatch.

## The formula and the plotted result differ

Ibañez, Methods, “Confidence intervals”, PDF page 14, uses z = 1.96. Write w for the conventional Wilson half-width, z √[p(1−p)/n + z²/(4n²)] / (1+z²/n). As printed, the limits are p ± [z²/(2n) + w]. Standard Wilson centers both endpoints at [p+z²/(2n)] / [1+z²/n], then adds or subtracts w.

The literal printed lower probability for male AR gives a reciprocal of **8,858**, compared with **4,381** by both Wilson and the plotted result. A one-event control at ATN1 (S7 D42/F42) gives a negative literal lower probability, whereas the Wilson result matches the plot. This checks the recipe as printed, without inferring which software ran. Use the primary counts where available.

## An additional male series and a version change

[Hiatt et al.](https://doi.org/10.1186/s13073-025-01454-4), Additional File 3, Tables S1–S3, report gnomAD XY_AR at **0.047659899%** (0.020359124–0.111529%). Under a conventional 95% Wilson interval with the normal quantile, **5/10,491** is the sole integer pair matching this precision for denominators 1 to 100,000. This reconstructs aggregate counts conditionally. The denominator is sex-specific. Possible participant overlap with other resources prevents assuming independence.

* The [AR entry](https://github.com/dashnowlab/STRchive_manuscript/blob/f88bfa1649e40fec1b5521e65459ae2c7de7b44d/data/STRchive-database.json) gives 38 as the minimum and [the accompanying gnomAD catalog](https://github.com/dashnowlab/STRchive_manuscript/blob/f88bfa1649e40fec1b5521e65459ae2c7de7b44d/data/gnomADcatalog1.json) specifies GCA and 40. [The XY calculation](https://github.com/dashnowlab/STRchive_manuscript/blob/f88bfa1649e40fec1b5521e65459ae2c7de7b44d/scripts/CalculatingPGsandConfidenceIntervals.R#L168-L184) uses an allele lower bound and a motif condition. Additional File 2, p. 14 already discusses the AR catalog and threshold discrepancy. Those rules differ from thresholding a CAG point estimate.
* The comparison columns in S3 reuse [an earlier source](https://github.com/dashnowlab/STRchive_manuscript/blob/f88bfa1649e40fec1b5521e65459ae2c7de7b44d/scripts/ComparisonwithTuccietal.R#L4-L44) explicitly identified as the [2023 preprint](https://doi.org/10.21203/rs.3.rs-3097805/v1). The script’s ratios reproduce 0.012930756% and 0.055530875%. Published Ibañez S7 D27:F29 gives 3/15,466 (100K GP) and 10/17,824 (TOPMed), or 0.019397388% and 0.056104129%. Use the published pair for the published study. Avoid counting these as additional cohorts when interpreting the gnomAD comparison.

Run `python3 review_check.py` offline with Python 3.8+. [Results](results.txt), [transcribed finite rows](reciprocals.tsv), [source and timing notes](audit.md), [source digests](sources.tsv). T, G, I and P identify studies in the order of the opening table. The fixed alternative intervals are mathematical checks and do not replace the published observations.

**Assessment at 03:18 UTC. Current impact 4/10.** For epidemiologists, use the primary numbers and explicit interval algorithm when combining evidence. Verify actual units and eligibility before pooling estimates. Confidence is high in the algebra and in the printed genome rows checked against their tables, limited for the unavailable Gardiner primary table. **Potential 6/10** if common-denominator, same-catalog comparisons materially change estimates used for recruitment or population screening research. This check does not determine the frequency of symptoms or recommend screening.
