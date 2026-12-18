# R06 | A liver–muscle association appears to be reported on the wrong scale

AI-assisted reanalysis of published aggregates · Preliminary · 18 December 2026 UTC · [Earlier imaging audit](../../../../clinical-ascertainment/README.md#de-08--paired-imaging-results-hide-individual-level-disagreement)

**The 2017 NIH plot is much closer to r = +0.66 than +0.43.** The published 0.43 is consistent with the **square** of the correlation. The distinction matters for evidence synthesis. A literal correlation of .43 would account for about 18% of the variation in a simple linear regression. The plotted pattern accounts for about 43% in this small sample. Treat the sample size and the statistic as unresolved in a formal meta-analysis until confirmed.

It is also worth asking exactly what the NIH protein study meant by thigh fat. A spectroscopy measure averaging quadriceps and hamstring voxels can answer a different question from MRI averaged over segmented thigh muscles.

## R06a–c | What the first paper actually supports

[Guber et al., Neurology 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/), Methods pp. 2482–2483, measured liver and muscle fat by proton magnetic resonance spectroscopy (MRS). The liver dome was the primary site. The thigh measure averaged quadriceps and hamstring locations. They used univariate regression to obtain R² and a P value. [Figure 1B, p. 2485](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/#F1) and the Results describe the liver–thigh association as r = .43 and P = .01.

**Forecast at 10:36, refuted at 10:37.** We first thought the figure might combine more than 20 cases because later panels explicitly pool two groups. Thirteen visible symbols fit the data region of B. The labels in the figure and Methods led us to consider R² as an alternative before opening the plot.

| Interpretation of .43 | Two-sided P with 13 observations | Two-sided P with 14 observations |
|---|---:|---:|
| Pearson r | .14249 | .12488 |
| R², positive slope | .01495 | .01089 |

These P values use the conventional simple-regression t test. Allowing the last printed digits to round, only the second interpretation can match both reported numbers at either denominator. This calculation suggests a possible explanation. Three further checks narrow it.

1. **Visible markers.** On the native figure from the [PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC5729799.1/PMC5729799.1.pdf#page=5) the estimated correlation of the 13 symbol centers is **.65677**. Its square is **.43134**. Its nominal two-sided P is **.01474**. The last digit is sensitive to reading accuracy.
2. **Line and spread.** The line in B rises about 1.125 thigh percentage points per liver percentage point. For an ordinary regression of thigh on liver, multiply that slope by the SD ratio from [Table 2, p. 2484](https://pmc.ncbi.nlm.nih.gov/articles/PMC5729799/#T2). The result is 1.125 × 14/24 ≈ **.656**. Rounding both SDs by half a point gives approximately .620–.694. This cross-check assumes the SDs refer to the same observations. The table lists 14 SBMA cases, so this premise needs checking.
3. **Neighboring panels.** After examining B we predicted that C–F would instead be near their labeled correlations. Rough image estimates of .625, .294, .441 and .305 are close to the reported .63, .31, .44 and .32. Overlapping symbols make these panels less reliable. The evidence gives no basis for systematically taking square roots across papers or across the whole figure.

**Denominator and overlap.** Group A had 22 people and group B 14. The authors explicitly combine groups for panels C–F, while the text discusses panel B alongside group B. An unseen coincident symbol could change the count. Allow two pixels of error per coordinate. The visible-data correlation lies between .639 and .675. If one extra symbol is exactly behind any of these, allowing the same reading error widens the outer bounds to **.563–.733**. This still excludes .43. Missing symbols elsewhere, unusual weighting, nonlinearity or a different analysis behind the line could evade these checks.

**10:38–10:45 results.** A first pass weighting interior pixels equally by marker gave .65658. Using the centers removes within-marker spread and gives .65677. Some choices of threshold or erosion split a symbol, preserve the line or lose small markers. [All settings](settings.csv) include failed counts. The primary 2017 selection uses a distance from background greater than five pixels and a grayscale cutoff of 125. The choice is retrospective. The original figure is not redistributed.

## R06d–e | A second paper in the same program

**10:39 forecast after seeing two captions, results 10:40–10:46.** [Johnson et al., Genes 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9222520/) studied 13 men with other motor neuron diseases in [NCT02124057](https://clinicaltrials.gov/study/NCT02124057), the protocol that also enrolled Guber group B. It used historical male controls from the earlier report. This is a check on reporting and measurement, with different cases and different outcomes. It cannot confirm the SBMA liver–thigh correlation.

On seeing [Figure 2's reported r and P pairs](https://pmc.ncbi.nlm.nih.gov/articles/PMC9222520/#genes-13-00936-f002), we predicted the squared-correlation reading and sample sizes of 11 and 13. Direct aggregate calculation from [Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC9222520/#genes-13-00936-t001) confirmed both counts. The chart and table agree on the positive direction. Their numerical details differ.

| Pair plotted against serum GGT | Reported r, P | Chart r, R², P | Table r, R², P |
|---|---|---|---|
| Liver dome fat, 11 | .58, .0063 | .7635, **.5829**, .00625 | .7402, .5479, .00919 |
| Serum ALT, 13 | .41, .018 | .6437, **.4144**, .01759 | .6136, .3765, .02573 |

Literal r values give P ≈ .061 and .164. The plotted values agree with **R²** and the reported P after rounding. This still leaves a separate table discrepancy. For both comparisons the tabulated mean of gamma-glutamyl transferase (GGT) exceeds the plotted mean. The corresponding outcome means for liver fat and alanine aminotransferase (ALT) agree to about .03 in their respective units in the primary read.

We examined 100 combinations per chart of marker thresholds, marker radii and tick thresholds. The table-minus-figure mean GGT difference was .89–.91 U/L in A and .76–.79 U/L in B. In both panels at least one entry in the **unordered** GGT frequency distribution cannot be reconciled even with six pixels of error at each symbol and tick, plus 0.5 U/L for table rounding. A single unmatched entry per distribution suffices at that tolerance. This cannot tell us if the same observation was involved, which version is correct, or why they differ. Different visits, a table transcription issue or figure processing could contribute.

The primary extraction uses local distance peaks to separate adjacent marks. Both counts hold across 20 settings per panel, with correlations .7633–.7637 and .6429–.6441. Simple erosion can merge nearby symbols and give 10 or 12 apparent marks. We retain those failures. The [publisher PDF](https://mdpi-res.com/d_attachment/genes/genes-13-00936/article_deploy/genes-13-00936.pdf) matched the copies retrieved from PMC and Europe PMC by SHA-256. These are copies of one paper.

## R06f | How much can the association carry?

**10:41 forecast after viewing the scatter, first results 10:43.** Restricting the liver range by dropping its three highest readings reduces the visible-point r to about .235. Removing just the largest actually increases r to .733. Thus leverage is more complicated than a single influential result.

| Omitted visible symbols | Possible subsets | Range of r | Subsets at nominal P ≥ .05 |
|---:|---:|---:|---:|
| 1 | 13 | .539–.753 | 1 |
| 2 | 78 | .332–.832 | 20 |
| 3 | 286 | .235–.896 | 117 |

These are overlapping retrospective sensitivity tests, without any justification for discarding high values. Range restriction alone can attenuate a real relationship. The original point-based Spearman estimate is .604 with exact two-sided P = .0320. Across all 24 untied orderings allowed by two-pixel uncertainty, P ranges from .01581 to .04986. At four pixels the upper value rises to .07762. Actual ties would need separate handling. None of these nominal probabilities accounts for choosing outcomes, panels or exclusion rules.

**Relevance to the protein study.** [Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383), Table 1 p. 3, Figure 4 p. 7 and Methods p. 11, cite Guber as the source study. They report 15 cases and 15 controls. [The association workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 row 40 and the 39 other NIH thigh tests, implies [14 pairs under ordinary Pearson testing](../../traits/). These studies are linked. No evidence inspected establishes that all visible points in the earlier figure occur in the later sample, that measurements are from identical visits, or that the thigh endpoint was computed identically. The registry gives actual protocol enrollment of 71 through November 2020 across groups. It cannot supply that mapping.

**Judgments.** R06a–c **5/10** for correcting how the effect would be extracted, R06d–e **4/10** for analytic checks in a comparator cohort, R06f **5/10** for design and influence. High confidence in the scale discrepancy from the figures, moderate that the intended statistic was R², low in cross-study matching or a causal mechanism. **Potential 6/10** if a common-visit analysis distinguishes a shared metabolic influence from separate muscle and liver relationships. Seek an aggregate count, slope, r, R², assay time and exact imaging region. A meta-analyst should preserve the printed value and request clarification. No correction linked to these two records was found in PubMed or Crossref.

### Replay

Use Python 3.12, NumPy, SciPy, Pillow, Beautiful Soup 4 with lxml and Poppler pdfimages. Download the [2017 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC5729799.1/PMC5729799.1.pdf), [2022 PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC9222520.1/PMC9222520.1.pdf) and [2022 XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC9222520.1/PMC9222520.1.xml) separately. Use assertions.

    python -B imaging.py PMC5729799.1.pdf PMC9222520.1.pdf PMC9222520.1.xml
    python -B check.py PMC9222520.1.pdf PMC9222520.1.xml

[Figures](figures.csv) · [Printed values and rounding](report.csv) · [Rank tests](rank.csv) · [Omissions](influence.csv) · [Frequency checks](scale.csv)

Pixel errors of size e can change each centered coordinate vector by norm at most e√n. Bound rotation by the arcsine of this norm divided by the original norm. Add the two rotation bounds before converting back to a correlation. The Spearman check uses dynamic programming over assigned ranks to count all 13! permutations by sum of squared rank differences. For each GGT reading, uncertain horizontal endpoints at 0 and 50 U/L give a maximum shift of 100e divided by axis length in pixels when both endpoints move together against the symbol. The frequency check minimizes the number outside this error allowance over all rearrangements. Only group results are saved.
