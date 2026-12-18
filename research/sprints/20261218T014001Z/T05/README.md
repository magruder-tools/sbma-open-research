# T01 and T05 · Is 36.9 meters a single-walk threshold?

**18 December 2026 UTC · AI-assisted, preliminary.** A small SBMA retest study gives a useful warning for trials. An intraclass correlation coefficient (ICC) near 0.99 can coexist with considerable variation between two walks by the same person. The published SBMA reliability values fit the **average of two measurements** much better than one measurement. Treat the quoted 36.9 m minimal detectable difference with caution when each visit contributes one walk.

## T01 · The second six-minute walk was longer on average

[Knak et al., 2017](https://medicaljournalssweden.se/jrm/article/download/10383/14103), Methods pp. 362–363 and Table I p. 364, measured two- and six-minute walks on two days 1–2 weeks apart, with a 30-minute rest between tests and randomized initial order held fixed on retest. The diagnosis-specific SBMA subgroup comprised 13 people. Test 2 minus test 1 was:

| Test | Mean change | SD of changes | Recomputed paired 95% interval for mean |
|---|---:|---:|---:|
| Six minutes | +14.0 m | 23.3 m | −0.08 to +28.08 m |
| Two minutes | −0.2 m | 18.7 m | −11.50 to +11.10 m |

The six-minute mean is comparable in size to half the 25.4 m descriptive annual decline in [Huggett et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11666247/), Results accompanying eFigure 1A. Sampling, visit timing and participant selection differ, and Danish participants could overlap. The comparison gives a sense of scale only. The central two-sided paired p for the six-minute change is about .051 from rounded values, consistent with the printed .05 to two decimals. The authors discussed a possible learning effect across neuromuscular diseases. The SBMA subgroup alone gives weak evidence for a repeat gain and no convincing two-minute gain. Day-to-day variability, motivation and familiarity remain plausible. Study Methods state that patient characteristics and distances appeared in [an earlier report](https://doi.org/10.1212/WNL.0000000000002332). Counting that paper as another replication would be inappropriate.

**A direct test is still possible.** [PIONEER v11](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=17), Table 1 p. 17 and §6.2.12 p. 42, schedules separate standing-start tests, with a second six-minute assessment on day 1. It gives no basis for subtracting the two-minute distance from the six-minute distance to isolate minutes 3–6. The [EU results](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download), Table 7 p. 11, document regional amendments removing and then restoring a baseline walk, with the restoration described as “Day 2 (Visit 2)” versus day 1 in v11. The [registry](https://clinicaltrials.gov/study/NCT06411912?tab=results) gives one baseline. Verify actual dates and dosing before labeling a second walk pre-dose. The [NIH dutasteride study](https://pmc.ncbi.nlm.nih.gov/articles/PMC3056353/) describes three two-minute attempts, using only the third. Test sequence matters when comparing studies.

**T01 decision.** Report the number of attempts and paired first-to-second changes before selecting a baseline. A standardized familiarization policy could be tested. **Impact 4/10**, moderate confidence about the table, low about a durable practice effect. **Potential 6/10** with independent pretreatment repeats and longer follow-up. No causal claim about trial changes.

## T05 · Which ICC fits the published numbers?

The [Knak paper](https://medicaljournalssweden.se/jrm/article/download/10383/14103#page=3) specifies two-way mixed absolute agreement and the formula for the minimal detectable difference (MDD95). The method does not unambiguously identify single versus average measurements. [Koo and Li, Table 3 and the test–retest section](https://pmc.ncbi.nlm.nih.gov/articles/PMC4913118/) distinguish these applications. The two hypotheses can be checked from the sample SDs and the paired changes without reconstructing participants.

| SBMA result | Published Table II, p. 365 | Single-test reconstruction | Two-test average reconstruction |
|---|---:|---:|---:|
| Six-minute ICC and 95% interval | .99 (.96–1.00) | .9793 (.918–.994) | .9895 (.957–.997) |
| Two-minute ICC and 95% interval | .96 (.85–.99) | .9147 (.743–.973) | .9555 (.853–.986) |
| Six-minute MDD95 with candidate pooled SD | 36.9 m | 50.67 m | 36.02 m |
| Two-minute MDD95 with candidate pooled SD | 25.2 m | 34.63 m | 25.02 m |

The last two rows use displayed input centers without intermediate rounding. The MDD95 application depends on the SD convention, so the single-test column is a sensitivity analysis. **Neither column establishes a replacement cutoff.**

### A check on the other diagnoses

Before viewing the other Table II values I predicted better agreement for an average of two than for a single test, having already seen Table I and the SBMA Table II entries. Across seven other diagnosis rows and both tests, the absolute-agreement ICC matched the printed two-decimal point values for **10/14 averages versus 4/14 singles** using central inputs. Allowing the Table I rounding ranges gave 11/14 versus 4/14. This is an internal check in the same publication. Results from the same diagnosis are dependent.

Two further checks were developed after seeing those results.

* With a standard approximate F interval, 11/14 average-measure lower endpoints versus 1/14 single-measure lower endpoints matched to the reported precision. The SBMA interval endpoints for both walks matched on the average scale.
* A plausible calculation uses the SD of all 2n distances stacked, an intermediate ICC rounded to three decimals and the published formula. A search of rounding-compatible inputs reproduced the ICC, standard error of measurement (SEM) and MDD95 **together** in both SBMA rows and 12/14 other rows. The corresponding single-measure calculation matched none. **Two rows remained unresolved**, myotonic dystrophy type 1 at two minutes and Becker muscular dystrophy at six minutes. Searches using no intermediate rounding, a root-mean-square visit SD or consistency ICCs yielded fewer joint matches. See [all variants](model_counts.csv). This is a post hoc fit among several variants. It cannot prove which software options or rounding steps the authors used.

### Why the distinction matters, and where it stops

Knak's paired SD gives a separate direct measure of agreement. For six minutes, 1.96 × 23.3 = **45.67 m**. Under a normal model, limits for repeat differences centered on the +14.0 m retest mean are **−31.67 to +59.67 m**. A 95% prediction interval for one new pair from the same distribution, allowing for uncertainty in the mean and SD, is wider at **−38.68 to +66.68 m**. With n=13 the SD itself has a normal-theory 95% interval of 16.71–38.46 m. These are short-interval measurement summaries. Perceived worsening, annual disease change and precision of a trial mean require separate evidence.

In the [Doreswamy supplemental workbook](https://doi.org/10.1371/journal.pdig.0001416.s001), repeating the existing project CO-04 check gives 4 of 9 complete cases with a measured 12-month decline of at least 36.9 m. At 45.67 or 50.67 m this becomes **3 of 9**. Using the lower retest limit (31.67 m decline) or lower prediction limit (38.68 m decline) returns **4 of 9**. Two of the participants crossing each scenario also had worsening on the walking item. The source study used a [39 m corridor](https://pmc.ncbi.nlm.nih.gov/articles/PMC13170876/), Methods under 6-minute-walk-test. Nine selected complete cases from 15 initially enrolled and different test conditions make this a sensitivity demonstration. The [Zanovello patient-anchored estimates](https://pmc.ncbi.nlm.nih.gov/articles/PMC13427789/) of 32.4 and 34.5 m address a different question. No patient is classified clinically here.

**T05 decision.** Do not describe 36.9 m as established single-walk measurement error for SBMA. Keep the CO-04 example labeled by its actual threshold and source. Ask for the single and average ICC output, precision used in the formula, SD definition, retest order and agreement plots. In a new study, distinguish one walk per session from an average of prespecified repetitions and estimate bias and variability separately. **Impact 6/10**, high confidence in the aggregate reconstruction, moderate confidence about the authors' implementation, low in portability. **Potential 7/10** if an independent pretreatment dataset links a prespecified protocol to stable within-person repeatability and patient-relevant change.

## Methods and audit trail

Let V = variance on day 1 + variance on day 2, d = mean paired difference, s = its sample SD and n = paired count. For two complete occasions the subject, occasion and residual mean squares are B = V − s²/2, J = nd²/2 and E = s²/2. Absolute agreement for one test gives (B−E)/(B+E+2(J−E)/n). For an average of two it gives (B−E)/(B+(J−E)/n), equivalently 2r/(1+r) for single ICC r. Consistency omits the J−E term. The pooled candidate variance is [(n−1)V + nd²/2]/(2n−1). Stacking is used solely for its descriptive SD. The published formula is MDD95 = 1.96 × √2 × SD × √(1−ICC). Auxiliary F intervals use the Satterthwaite approximation, cross-checked against the [psych ICC implementation](https://github.com/cran/psych/blob/master/R/ICC.R) under case 2. The two-way absolute-agreement point and interval formulas coincide numerically for the corresponding fixed-occasion and random-occasion calculations.

The point check uses ±.005 for two-decimal reporting. Rounding intervals follow printed decimal precision and include possible ties. Joint compatibility searches 11 interior values along each of three axes per row (variance sum, difference mean and difference SD) with differences constrained by both visit means. It requires the three-decimal ICC to fall within .005 of the displayed ICC, with a tolerance for floating point ties, and the SEM and MDD95 to lie within .05 m of the displayed numbers. A positive match supplies a continuous-moment example. A miss in the grid cannot exclude every possible calculation. No integer constraint on walked meters was assumed.

**Chronology, 18 December 2026 UTC.** T01 forecast at 01:44:33, paired result by 01:50:52. T05 arose from seeing those SBMA values. The other-diagnosis prediction was recorded at 01:51:14. Table II checks started at 01:54:54. At 01:55:47, before reading the workbook, I predicted at least one fewer crossing under the two larger symmetric sensitivities, with possible preservation using a retest-centered lower limit. This held by 01:56:45. The new-pair prediction limit was added afterward. The arithmetic and conditional interpretation were checked again at 02:01. No correction to Knak's tables was identified in targeted Europe PMC searches by title, DOI and author or in the Crossref relation fields. These searches cannot exclude a correction elsewhere.

### Reproduce

Run `python3 reproduce.py` using Python 3.10+ and SciPy. It reads [aggregate inputs](moments.csv) and writes [ICCs](icc.csv), [SBMA retest summaries](sbma.csv), [interval counts](interval_counts.csv), [sensitivity](sensitivity.csv), [model counts](model_counts.csv) and [aggregate compatibility examples](compatibility_examples.csv). Source values were checked against rendered pages and independently extracted with Poppler.

* `python3 inputs_from_pdf.py` uses Poppler's `pdftotext` and the public article, with a curl fallback. Pass `--pdf path/to/article.pdf` if needed.
* `python3 check_thresholds.py` uses openpyxl and reads the public PLOS workbook in memory, Sheet1 columns A/B for pairing, G for the walking item and AF for distance, rows 2–31. It writes [aggregate counts only](thresholds.csv). The optional `--workbook` argument accepts a local copy. The source is hash-checked. Use visit 3 minus visit 1 among participants with measured distances on visits 1, 2 and 3.

All underlying results above are secondary checks. The publication pages, protocol, registry, workbook and cited methodological materials were inspected. No copyrighted papers or participant rows are distributed.
