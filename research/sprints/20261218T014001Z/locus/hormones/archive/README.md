# Which visit was which?

**L12h–k · 18 December 2026 UTC · preliminary, AI-assisted** · [SBMA rationale and published results](../) · [Archive and rerun](methods.md)

## L12i | Balanced totals hide broken pairs

**13:40–46.** The [Australian trial](https://doi.org/10.1038/s41591-025-04023-9) provides a useful independent check on the response of SBMA blood markers to drugs that alter sex hormones. There is a trap when reusing [the deposited data](https://www.ebi.ac.uk/pride/archive/projects/PAD000016). In both public metadata tables, the spironolactone arm has 20 entries at baseline and 20 at six months. Only **16 of 20 people have one visit of each kind** under those labels. Four entries disagree with both the name suffix and the visit in the assay file. Those two fields agree across all 40 entries.

Which interpretation survives an external check? Compare simple unadjusted mean changes to Supplementary Table 1 (ST1) in the publication across 5,277 uniquely matched targets.

| Visit source | Correlation with ST1 | Mean absolute gap in NPX | Sign agrees with ST1 |
|---|---:|---:|---:|
| Embedded group and suffix | **.99907** | .0126 | 5,227 |
| External phenotype column | .73827 | .1867 | 4,355 |

The label choice changes **906 directions**, including 12/38 matched SBMA markers. Among the 91 published discoveries in this arm, no signs change. For EDA2R the embedded visit gives +.025 and the alternative +.171, versus the published +.015. The other arm gives r=.99788 with either method. [Agreement checks](agreement.csv) include exact matches only and larger effects.

This finding supports the published analysis. For secondary use, check pair completeness and keep the original files and a record of the choice of visit field. Only the original visit key could verify provenance. **4/10** for reuse, high confidence about the conflict.

## L12h | Compare changes directly between arms

**13:42–46.** Both arms also received estradiol. Each mean is six-month minus baseline NPX in 20 paired observations. The last two columns compare those changes between arms. Intervals are pointwise 95%, q adjusts the between-arm screen of 5,277 targets.

| Protein | Cyproterone acetate (CPA) | Spironolactone | CPA minus spironolactone (95% CI) | q |
|---|---:|---:|---:|---:|
| ART3 | −.314 | −.224 | −.090 (−.288 to .108) | .833 |
| MSTN | −.469 | −.512 | .043 (−.203 to .289) | .940 |
| EDA2R | .198 | .025 | .173 (.007 to .339) | .808 |
| INSL3 | −5.345 | −1.749 | −3.596 (−4.495 to −2.697) | .000019 |
| SPINT3 | −7.908 | −3.518 | −4.389 (−5.941 to −2.838) | .0044 |
| PRL | 1.382 | .192 | 1.190 (.855 to 1.526) | .000039 |

[Paired results](effects.csv) · [All screen counts](screen.csv) · [Sensitivity](sensitivity.csv)

* Adjusting within each arm, the simple paired analysis recovers 244/245 CPA and 91/91 spironolactone discoveries. Adjusting jointly over 10,554 comparisons still gives q<.007 for ART3 and MSTN under CPA, .115 and .00046 under spironolactone. Neither arm includes an untreated time control.
* Ten between-arm contrasts have q<.05. None belongs to the matched 38. Besides the three striking responses above, **EDDM3B** differs by −1.347 NPX (q=.0318). The others are NELL1, CFC1, CXCL13, SPOCK1, RTBDN and REN. A difference in within-arm significance alone cannot establish a treatment difference.
* Arms use **different source files and analysis reference sets**. A stable additive file offset cancels within pairs. Visit-by-file artifacts, scale compression or unequal detection limits would remain. [Technical controls](technical.csv) and well-position checks cannot prove equivalence. Ages at follow-up can differ from baseline. The simple paired means need not duplicate covariate-adjusted estimates.

**5/10 today** for those choosing trial markers. High confidence in the arithmetic and lower confidence about drug specificity. In SBMA, measure the endocrine response alongside tissue and function. A blinded time series within an SBMA trial could raise this to 7/10 if therapy alone moves a proposed progression marker.

## L12j/k | Two weak explanations

**13:42 prediction, 13:52 results.** I expected changes in ART3 to track the reproductive marker INSL3 more strongly than MSTN would. Within spironolactone the rank correlations are .358 and .362. Subtracting the median background change gives .570 and .564. Within CPA they are .232 and .337 uncentered. The prediction lacks support. Subtracting the background also shrinks the ART3 mean to −.066 under spironolactone and −.213 under CPA. Both MSTN means remain below −.35. This adjustment can remove genuine biology.

The related hypothesis that EDA2R tracks prolactin also fares poorly. Changes correlate .044 under CPA and .239 under spironolactone using the plasma PRL assay. In a separate, very small cross-sectional check from the archive, EDA2R is higher in third than first trimester (+.89 NPX, nominal P=.035, q=.285, 14 vs 3). After centering, nominal P=.081. PRL itself has nominal P=.224 before centering. No inference about a pregnancy trajectory or about men with SBMA follows. [Tracking](tracking.csv) · [Exploratory comparison](gestation.csv)

**L12j 3/10, L12k 2/10.** Moderate confidence about the failed ordering, little precision for distinguishing correlations and little evidence for a prolactin link. Use direct serum hormone measurements and a larger paired sample before attributing marker changes to an endocrine pathway. One different pair of correlations merits further study under **L13d**.
