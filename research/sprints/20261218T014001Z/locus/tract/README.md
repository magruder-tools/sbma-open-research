# A testable mismatch between two reproductive tissues in SBMA

**L13a/b/d/f–h · AI-assisted, preliminary · 18 December 2026 UTC** · [Sources, statistical limits and rerun](methods.md) · [Paired intervention audit](../hormones/archive/)

**Should a study of androgen action measure what a target tissue produces as well as what the testes produce?** A reanalysis of existing blood studies suggests a way to ask. Two proteins with strong expression in epididymal cells, **SPINT3** and **EDDM3B**, have lower estimates in both SBMA discovery cohorts. **INSL3**, associated with Leydig cells in the testis, has a positive estimate at both sites. All three drop in a separate study of profound hormonal change. The most informative measurement could be their divergence. No direct measure of receptor activity, fertility or individual risk follows from these data.

## L13b/f | Only two of the top ten fall at both SBMA sites

Start with the six largest positive male coefficients in a UK Biobank reference matched to 2,703 assays. The two SBMA columns give case-minus-control changes in log₂ units. The Australian columns give six-month changes on another Olink version with estradiol and either cyproterone acetate (CPA) or spironolactone. Compare patterns within a source. A unit need not have the same biological meaning across assays.

| UKB rank | Target | NIH | UCL | CPA | Spironolactone |
|---:|---|---:|---:|---:|---:|
| 1 | **SPINT3** | **−3.514** | **−1.101** | −7.902 | −3.500 |
| 2 | INSL3 | +.305 | +.332 | −5.354 | −1.728 |
| 3 | KLK3 | −.702 | +.372 | — | — |
| 4 | **EDDM3B** | **−1.180** | **−.521** | −2.644 | −1.324 |
| 5 | ACRV1 | +.631 | +.395 | −1.392 | −.708 |
| 6 | TEX101 | +.276 | +.648 | −2.090 | −.906 |

[Rows, detection and precision](focal.csv) · [All comparison sets](groups.csv) · [Neighbor ranks](ranks.csv)

**The NIH result drives the lead.** SPINT3 and EDDM3B rank first and seventh from the bottom among 2,914 NIH effects, with adjusted P=.000107 and .000825. At UCL the ranks are 144 and 477. Raw P=.117 and .089, adjusted P=.394 and .336. INSL3 is imprecise at both sites (P=.209 and .437). The signs do not establish preserved Leydig function. NIH total and free testosterone are also imprecise, with small positive estimates. These are summaries of different measurements. There is no linked individual analysis of a hormone response.

**Why the usual list misses this.** The original [SBMA discovery study](https://insight.jci.org/articles/view/176383) selected 40 shared proteins. SPINT3 and EDDM3B miss the UCL adjusted threshold. Only **13 of 30** NIH measurements of SPINT3 and 21 of 30 of EDDM3B are above the reported detection limit, compared with 63 of 63 for each at UCL. Below-limit estimates can exaggerate, attenuate or destabilize a contrast. The [existing detection discrepancy](../../assay/context/) makes the precise NIH magnitude especially fragile.

**L13d, 13:52.** In 20 paired spironolactone observations, the two largest absolute correlations of change with INSL3 among 5,276 other targets are SPINT3 (Spearman .910) and EDDM3B (.806). Their mutual correlation is .869. They remain first and second after subtracting each person's median background change (.874 and .833). Under CPA, however, the corresponding correlations with INSL3 are −.062 and .238. A compressed response range, measurement limits or true biological differences are plausible. These post hoc screens used the same trial that suggested the targets. [Tracking results](../hormones/archive/tracking.csv) and [multiple testing](../hormones/archive/methods.md).

## L13f | Try to break the interpretation

* **General decline in proteins higher in men?** Only the two index targets fall at both SBMA sites among the top ten. All nine with exact trial matches fall under both hormone regimens. Among the top 30, six others fall at both SBMA sites. Relative to the 30 nearest non-index proteins on sex, age, BMI, three detection fractions and assay variation, the NIH effects rank 1st and 3rd lowest of 31. At UCL the ranks are 2nd and 5th, yet rank 6th and 7th by t statistic. True matches are scarce for such extreme sex effects.
* **One reproductive system moving together?** Among eight other HPA group- or tissue-enriched epididymal targets, three fall in both sets. Among 19 other markers with epididymal principal cells listed, only two do. Only one of seven prostate-enriched markers falls in both. ACRV1 and TEX101 have positive SBMA estimates even though they decline under both Australian regimens. This argues against a simple prediction that all markers of spermatogenesis, reproductive impairment or hormone suppression will move together.
* **Choice of comparator?** Differences from INSL3 have negative point estimates at both sites. The interval includes zero at UCL even for the pair averaged together. At NIH both individual comparisons fail Holm correction across 2,913 possible contrasts to INSL3 using conservative marginal tests. Neither association constitutes a replicated discovery. ART3 also diverges from INSL3, including at UCL, and has a strong muscle alternative.

| Group contrast minus INSL3 | NIH (95% interval) | UCL (95% interval) |
|---|---:|---:|
| SPINT3 | −3.82 (−5.72 to −1.92) | −1.43 (−4.05 to 1.19) |
| EDDM3B | −1.49 (−2.57 to −.40) | −.85 (−2.55 to .85) |
| **Equal weights on both** | **−2.65 (−4.26 to −1.04)** | **−1.14 (−3.47 to 1.18)** |
| ART3 | −1.82 (−2.84 to −.80) | −1.57 (−2.89 to −.25) |

The [pointwise intervals](bounds.csv) allow every dependence structure between estimates, assuming the individual t intervals are valid. No post-selection coverage guarantee. A difference of fitted coefficients can differ from fitting a within-person endpoint, especially at UCL with repeats. Different scales, shared technical noise and nonlinear responses all complicate interpretation.

## L13a | Why the tissue attribution matters

**13:33 clue, 13:43 source check.** [Nguyen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823392/), Discussion paragraph on testis volume, already identify SPINT3 as the leading UKB sex association and a large treatment response. Their interpretation emphasizes testis and seminal vesicle and a role in sperm production. Two sources they cite sharpen the question.

1. [Clauss et al., Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC3209443/) report a strong human epididymal transcript signal, much less in seminal vesicle and no signal in testis in that tissue panel.
2. [Robertson et al., Fig. 9a–c and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC7436996/) report no significant litter size or number deficit after losing mouse Spint3 alone. Spint4/5 and Ces5a had different results. [Kent et al., Discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC11665854/) explicitly distinguish single-gene and multi-gene results. These experiments cannot settle a human protein's function.

The [Human Protein Atlas](https://www.proteinatlas.org/ENSG00000101446-SPINT3/tissue) lists seminal vesicle and epididymal RNA, including an epididymal principal cell signal. Its protein tissue specificity field says “Not detected.” [EDDM3B](https://www.proteinatlas.org/ENSG00000181552-EDDM3B/tissue) shows far stronger epididymal RNA. [INSL3](https://www.proteinatlas.org/ENSG00000248099-INSL3/tissue) includes testicular and ovarian RNA. These facts motivate comparing compartments. They cannot identify the source or function of circulating protein.

## L13g/h | What would separate the explanations?

**14:01–04, exploratory.** Reproductive impairment is already known in SBMA. Older and international evidence includes [progressive spermatogenic impairment](https://pubmed.ncbi.nlm.nih.gov/26901084/), [seminal vesicle atrophy](https://pubmed.ncbi.nlm.nih.gov/41811049/) and [normal seminal plasma biochemistry despite severe impairment](https://pubmed.ncbi.nlm.nih.gov/33377719/). These selected reports provide no estimate of frequency. In [nonobstructive azoospermia unrelated to this SBMA comparison](https://pubmed.ncbi.nlm.nih.gov/17928628/), epididymal **FAM12B** (EDDM3B) transcript was higher. Tissue amount, local expression, secretion into a duct and transfer to blood are different processes. These four comparisons use the primary abstracts.

**An economical next test.** Decide on the two marker contrasts and the treatment exclusions in advance. Start with masked, contemporaneously processed samples from genetically confirmed SBMA, healthy men, men with another motor neuron disorder and, if available, men with reproductive impairment without SBMA. Include a separate group exposed to androgen suppression. Resolve the detection range with orthogonal quantitative measurements before interpreting fold changes. Collect morning LH, FSH, testosterone, SHBG, DHT and INSL3 together, plus medication history, age, metabolic state and independent measures of reproductive gland function and volume where appropriate and consented. Measure the markers together on plates containing every group. Keep ACRV1, TEX101 and a prostate comparator. Ask whether the pair stays depressed **at comparable gonadal output** and whether unrelated reproductive disease reproduces the split. Check these separately from muscle severity. Serum hormones may themselves respond to feedback.

A result limited to one plate, a low-end assay effect, a drug exposure or general reproductive pathology would substantially downgrade the receptor hypothesis. A result independent of those factors would justify a longitudinal study of androgen action in a non-muscle tissue. It would still require evidence that this tells us anything about muscle or clinical response.

**Impact now.** L13a 4/10 for tissue attribution, L13b/d/f 5/10 for assay selection, L13g 3/10 and L13h 4/10 for study design. High confidence in the source checks and readout arithmetic. Moderate confidence in a pattern worth retesting, low confidence in a receptor mechanism. **Potential 8/10** if independent human cohorts reproduce the split on orthogonal assays, distinguish tissue response from gonadal output and show useful changes under an intervention that targets androgen signaling. The agreement of several analyses of the same datasets cannot deliver that evidence.
