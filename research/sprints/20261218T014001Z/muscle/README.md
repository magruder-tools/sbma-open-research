# Muscle RNA in SBMA and its comparators

**Preliminary, AI-assisted public-data reanalysis · 18 December 2026 UTC.** No clinical or treatment inference. [Forecasts](forecasts.md) · [Methods and replay](METHODS.md) · [Input URLs and hashes](data.csv) · [Aggregate results](results/)

## M09b–c · Muscle RNA after injury and denervation

[An independent injury comparison](M09bc.md) challenges the interpretation of M02. Four common markers and our earlier denervation score also rose strongly during early muscle regeneration. A new comparison separated the two perturbations in held-out whole muscle and failed a fasting control. It barely moved in the disputed treatment comparison. T showed particularly low mature muscle RNA. [Methods and replay](M09bc-methods.md)

## M09a · Why transcript coverage alone falls short

[Reading only the final 600 bases](M09a.md) still gave treated libraries 38% of the muscle-marker share in disease controls. This comparison uses the two AR100Q arms alone. A modest difference in read coverage warrants scrutiny, and sample origin or composition remain unresolved.

## M08 · A broader check on the nominal wild-type RNA

[Reference profiles from 17 studies](M08.md) helped test whether cell division or muscle development explained the unusual comparison in M05b. Adding two related neural cell line backgrounds lowered held-out chromosome prediction error by 54–58% for the nominal wild-type group and under 3% for the others. This strengthens the case for a sample audit. It cannot identify a specimen. [Reproducible methods](M08-methods.md) · [M08b challenge in 64 new groups](M08b.md)

## M07 · Serum creatinine and endurance within SBMA

[Among 65 men with SBMA](M07.md), serum creatinine retained a correlation of −0.457 with a limb and neck endurance score after accounting for measured lean mass. The negative sign survives adjustment for cystatin C under explicit common-sample assumptions. The exact effect and clinical usefulness remain uncertain. [Bounds and independent check](M07-methods.md)

## M06 · Which way does the reported treatment contrast point?

[Two mouse muscle papers compared](M06.md) show that 429 of 435 genes in both lists changed in the same direction under nominal treatment and in an 8-week disease comparison. The concern persists with genes selected in separate studies, even after leaving out the questionable WT group. Shared muscle pathology, sample differences and batch effects remain plausible. [Methods and replay](M06-methods.md)

## M05 · Check the RNA sample map before reusing the 674-gene list

[M05b and M05a](M05.md) examine a large discrepancy between nominal WT quadriceps and other muscle samples, opposite assay directions under treatment, nine rescue classifications and a separate archive label conflict. [Methods](M05-methods.md)

## M03 · A pooled human protein–creatine association

[The autopsy study’s Figure S3](M03.md) gives a pooled correlation of 0.776. Removing diagnosis means gives about −0.022. Among 216 possible within-diagnosis pairings, 208 still give a nominally significant pooled correlation. The three SBMA points alone show a positive trend. The mechanism within SBMA remains unresolved.

## M04 · Human muscle troponin

[What can the biopsy figure support?](M04.md) The plotted TNNT2 difference remains large after a worst-case subset check. The relation of sixteen points to nine people needs clarification. Independent human aging cohorts and an ALS scale discrepancy provide context.

## M02 · Denervation-like RNA fell, the AR-deletion comparison was fragile

**Additional qualification · 04:32 UTC.** The [M09c check](M09bc.md) found the earlier denervation score rose by 4.30 log2 units at day four of acute muscle injury and 2.94 at day seven. The decline in the ASO contrast can reflect shared responses to injury, regeneration or loss of nerve input. Direct evidence of reinnervation would require independent tissue or physiological measurements.

**Revised interpretation · 03:08 UTC.** The [training-set challenge](M02-challenge.md) weakens the initial interpretation below. Denervation-like RNA fell in 1,000 of 1,000 resampled panels. The AR-deletion score rose in just 571 of 1,000 despite consistent external calibration. An alternative based on AR binding and expression showed almost no change with treatment. Keep the denervation-like shift as a finding in these mice. An additional loss of normal AR function cannot be inferred from these scores.

**Original finding · 01:56 UTC. Directional prediction met, sensitive to gene selection.** A prior project check (ME-03) found a broad denervation pattern remaining after treatment. That observation can miss a change from baseline disease. Here two gene sets chosen entirely outside SBMA separate two simultaneous shifts in an old mouse cohort. Researchers comparing interventions could track both and include a wild-type drug arm.

We used one score based on muscle-specific androgen receptor (AR) deletion, called A below, and another based on prolonged surgical denervation, called N. Each score compares the mean log2 RNA of 25 genes that rose with that of 25 genes that fell in its training model. A positive difference means greater resemblance to that model. The two scores have different dynamic ranges.

| [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) · 52-week male tibialis anterior, 4 mice per group | AR deletion A | Denervation N |
|---|---:|---:|
| Mutant vehicle minus wild type | +0.550 | +1.065 |
| Mutant ASO minus mutant vehicle | +0.116 | −0.355 |
| Mutant ASO minus wild type | +0.666 | +0.710 |
| Treatment effect after each single mouse omission | +0.088 to +0.132 | −0.427 to −0.289 |
| Treatment effect from authors’ log2 fold changes | +0.148 | −0.349 |

ASO is an AR-directed antisense oligonucleotide administered from weeks 26 to 52. All four treated mice scored above all four vehicle-treated mutants on A and below them on N. The treatment effect on A minus N was +0.470. Each of these three two-sided exact label probabilities was 2/70, or 0.0286. Each became **0.114** after Holm adjustment over the four planned treatment tests including M01. At this sample size even complete separation cannot pass the first Holm threshold. Animals differ across groups. The comparison does not track changes within a mouse.

### Evidence for and against interpreting the scores

* **AR signaling.** Independent female gastrocnemius [GSE152756](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152756) provided a specific check. Adding dihydrotestosterone (DHT) moved A by −1.351 with functional myofiber AR and −0.037 after myofiber AR deletion. Under DHT, deletion versus control was +1.416, three mice per arm. In another study, A rose +0.620 with androgen withdrawal in wild-type males and fell −1.066 with DHT in wild-type females, in different muscles ([GSE299080](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE299080)). All three planned directions held.
* **Surgical nerve loss.** At 21 days in [GSE217928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217928), whole tibialis anterior and isolated extensor digitorum longus fibers had N differences of +5.449 and +4.472. A also rose +0.458 and +0.184. The isolated-fiber result argues that a shift in nonmuscle cells alone is unnecessary for a large N increase. A can respond to nerve loss too. Neither readout is specific.
* **Tissue and model.** In [GSE296707](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296707) 26-week diaphragm, disease versus muscle-specific mutant transgene rescue was +0.747 for N but −0.104 for A. Both regions gave similar differences ([regional checks](results/regions.csv)). These littermates retain native mouse AR. Model, muscle, age, timing and transgene design differ from the knock-in ASO comparison. The similar directions for *rescue minus disease* caution against assigning the A shift entirely to removal of native AR activity by the ASO.
* **Gene selection.** No single gene deletion erased either primary direction. Changing from 25 to 10 to 50 genes **per sign** gave +0.116, +0.092 and −0.016 for A, versus −0.355, −0.204 and −0.317 for N. The authors’ differential-expression table produced a near-zero A change with 50 per sign too. N also rose in non-SBMA polyglutamine disease models and modestly in unloading. Muscle fiber type, damage, remodeling, loading and tissue composition remain credible explanations.

**Judgment.** Current impact 5/10 for preclinical interpretation. Confidence is high in the arithmetic, moderate in a treatment-associated fall in N in this data set and low in the incremental A shift as evidence of loss of physiological AR function. Potential 7/10 if the separation recurs with matched muscle function in an independent intervention experiment. The most informative comparison is randomized wild-type and mutant mice with and without the same ASO. Measure matched innervation, force, fiber composition and prespecified RNA panels per mouse. Compare against a strategy preserving native AR. A matched wild-type ASO arm would help isolate consequences of losing normal AR signaling.

[Training AR loss](https://doi.org/10.1002/jcsm.13251) · [Training denervation](https://doi.org/10.1038/s41597-019-0185-4) · [Kuo et al.](https://insight.jci.org/articles/view/203215) and [Supplemental Table 4](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) · [Gene sensitivity](results/gene_sensitivity.csv) · [DHT interaction](results/DHT_interaction.csv) · [Authors’ score check](results/source_scores.csv)

## M03 · Creatine-transporter RNA depends on the reference

**Follow-up · 03:09 UTC.** The [published cluster tables](M02-challenge.md#m03-reference-genes-and-m02-cell-composition) show that both reference genes appear in several compartment-specific marker lists. The transporter itself is unlisted, leaving its source uncertain.

**Strong prediction failed · 01:56 UTC, reference check 01:59 UTC.** In [Hijikata et al., Figure 3](https://doi.org/10.1002/acn3.324), autopsy muscle from three people with SBMA showed lower SLC6A8 expression than ALS and other disease comparators. The [supplemental methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC4931718.1/ACN3-3-537-s001.docx) used beta-2 microglobulin for RNA and GAPDH for immunoblots. A transporter change could make serum creatinine harder to interpret as a pure marker of muscle quantity. The available mouse RNA does not show a consistent reversal by ASO.

| 52-week mouse Slc6a8 log2 difference | Mutant vehicle minus wild type | ASO minus mutant vehicle |
|---|---:|---:|
| Counts per million | +0.435 | −0.204 |
| Median-ratio normalization | −0.240 | +0.045 |
| Relative to Acta1, Ttn and Des | +0.368 | −0.323 |
| Relative to B2m RNA | −0.059 | −0.728 |
| Relative to Gapdh RNA | +0.883 | −0.687 |

The authors’ [Supplemental Table 4](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) independently supports the median-ratio direction in the same animals. The disease log2 change was −0.242 (adjusted P 0.00037, row 3824). In the ASO sheet Slc6a8 changed +0.046 (adjusted P 0.670, row 10715). B2m changed +0.984 (adjusted P 0.0478, row 3193) and Gapdh +0.735 (adjusted P 1.14 × 10⁻¹⁴, row 68). Both potential denominators move. The B2m ratio fell in both GSE217928 denervation preparations too. The ASO B2m estimate is variable, and treatment could affect cellular composition. RNA of Gapdh here cannot establish how GAPDH protein behaves in the human immunoblot.

In [GSE297069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297069) induced human muscle cells, one of two affected line means lay below the mean of the two controls on vehicle with either library scaling. Both were lower relative to the structural panel, which may itself vary with differentiation. No human drug-response or clinical claim follows. The 26-week mouse diaphragm disease contrast likewise changed sign between total-count and median-ratio scaling.

**Judgment.** Current impact 5/10 for assay design, high confidence in the reference sensitivity, low confidence about transporter function. Potential 7/10 if the same problem explains divergent creatine measurements in human tissue. Verify multiple references and external standards alongside transporter protein, measured uptake and muscle creatine in matched samples. These mouse comparisons cannot invalidate the human tissue result or determine an effect on serum creatinine.

[Fold changes and uncertainty](results/contrasts.csv) · [B2m comparisons](results/b2m.csv) · [Source rows](results/source_checks.csv) · [B2m source rows](results/b2m_source.csv)

## M01 · A junction RNA ratio is too fragile for this assay

**Strong prediction failed, unloading test unavailable · 01:56 UTC.** Fetal versus adult acetylcholine receptor subunit RNA (Chrng/Chrne) increased +0.992 log2 in 52-week mutant versus wild type, below the predicted >1, and declined −0.998 with ASO. The treated-versus-wild-type mean was close to zero. The treatment probability was 0.343 and the approximate 95% Welch interval spanned −3.80 to +1.80. Low counts matter more than the narrow miss. Across all 12 libraries, median Chrng was six expected reads and one was zero. Changing the raw-count offset from 0.05 to 2 moved the disease estimate from +1.754 to +0.582. The intervention also increased the denominator Chrne ([Supplemental Table 4](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx), ASO sheet row 1251, +0.783, adjusted P 0.00127).

GSE217928 surgical denervation yielded large ratio changes (+8.607 in whole muscle and +7.114 in isolated fibers). The male [GSE240814](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240814) workbook lacked a uniquely mapped Chrng row. Its filtered matrix cannot resolve the negative control. Gamma re-expression, changes in the mature subunit, regeneration or the amount of junction-containing tissue could each affect this ratio. Prior work found regional differences in [Chrne and Chrng RNA, Figures 1 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC6470984/) and a mismatch between [gamma protein and junction pathology, Figure S9](https://pmc.ncbi.nlm.nih.gov/articles/PMC9258097/). A [related histology study, Figure 3](https://www.jci.org/articles/view/182955), does not link RNA to innervation per animal.

**Judgment.** Current impact 3/10 for choosing measurements. High confidence in the low-count problem and low confidence in a biological treatment change. Potential 5/10 if targeted, paired subunit measurements predict junction physiology in a matched tissue series. Keep both components visible and quantify them separately from junction structure.

[Raw-count coverage](results/coverage.csv) · [Prespecified and sensitivity estimates](results/contrasts.csv)
