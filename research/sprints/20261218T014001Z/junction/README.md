# Which muscle looks more vulnerable depends on what was counted

**P61c–j · 18 Dec 2026, 17:53–18:14 UTC · AI-assisted · Preliminary · One mouse study.** The dominant uncertainty is the link from junctions or fibers back to mice. The printed distributions still answer a useful, narrower question about the tissue shown.

**For the lab selecting endpoints.** Keep the small, darkly staining fiber phenotype in the transgenic model as a lead. Avoid prioritizing tibialis anterior (TA) over soleus on the strength of fragmentation alone. Pair area and intensity on each fiber, retain mouse and image identifiers, measure function in the same muscles, and estimate the genotype-by-muscle difference first. A single table indexed by mouse, muscle, field and object with both measurements and an inclusion flag would settle much of this.

[Molotsky, Liu, Lieberman & Merry 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9258097/) · [DOI](https://doi.org/10.1186/s40478-022-01402-y) · [Additional file 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9258097.1/40478_2022_1402_MOESM1_ESM.pdf). Inspected main methods, results, discussion, figures and original PDF supplement, including extracted text and enlarged page images. No linked correction located in the Crossref record, Europe PMC core/title check or OpenAlex retraction flag on Dec 18. This is a reporting audit of the available version. No individual measurements or author clarification.

## P61g · Two traits in the same comparison

Take one independent draw from each genotype's plotted fiber distribution. How often could the model fiber have **both** a smaller cross-section and higher NADH-diaphorase staining than the control? The paper presents separate histograms. Its methods describe selecting a fiber and measuring both quantities. If the two histograms represent the same fiber population with the same weights and common bin edges across arms, we can bound the answer without guessing which size went with which intensity.

![Bounds on joint fiber comparisons](fibers.svg)

**Figures 8B–E, G–J and L–O, PDF p. 14.** Even with adverse pairing and all within-bin ties lost, both features occur together in a majority of comparisons for transgenic gastrocnemius (GA) and TA. The upper bound in transgenic soleus is well below the lower bounds in those two muscles. All three knock-in ranges include a majority and its opposite. The latter result leaves the comparison open. A majority is a deliberately strong criterion. Under identical distributions with positively related scores it can approach one half, with independence and continuous traits it is one quarter.

A further three percentage points of error in *each* cumulative curve leaves lower bounds of 56.0% and 51.4% in transgenic GA and TA. Five points allow both below half. Yet at five points the two lower bounds (48.9%, 44.4%) still exceed the transgenic soleus upper bound (38.5%). These envelopes test recording or modest weighting differences. They do not cover unrestricted differences in the sampled fields or mice. The same animal can contribute many comparisons. No mouse-level uncertainty, longitudinal pairing, causal link to the junction or individual fiber switch is identified. The paper itself distinguishes metabolic staining from myosin isoform changes and calls its PGC1α result inconclusive.

## P61c · A different question for fragmentation

The paper reports a significant fragmentation difference only for TA. That contrast survives reconstruction. **The contrast of two differences is a separate calculation.**

* Junction methods specify three mice per genotype, at least 20 junctions per muscle. Additional file 1 Table 1, PDF pp. 15–17, says >20 per muscle per genotype. Fig. 1 and 4 legends distinguish a Student test for fragmentation from Mann–Whitney distribution tests. The table footer is generic. Of 60 other Table 1 P entries, 28 are below .05 and 34 below .10. For an exact two-sided rank test on one value per mouse, three versus three, the smallest attainable P is 2/20 = .10. A much smaller P may describe a distribution of junctions. It cannot be read as an exact animal-level rank result. The original testing data and weighting remain unknown.
* With n = 3 in each arm, all six printed fragmentation P values are reproduced to within .00026 by two-sided equal-variance t tests. In transgenic TA the increase is 16.561 percentage points, nominal P .02483. A six-test Bonferroni illustration gives .149. The corresponding changes in GA and soleus are 15.060 and 11.455 points. The stronger P in TA reflects its smaller reported dispersion in part.
* Suppose each animal contributed a value in each muscle. For that pair of muscles within a genotype, the SD of the difference lies between the absolute difference and the sum of the two SDs. Across all correlations, the TA minus soleus difference in changes of 5.106 points gives two-sided P .356–.737 on four degrees of freedom, or .355–.738 with outward rounding. The lowest conservative P bound over six muscle pairs across two models is .292. Welch uses the same standard error here and at most four degrees of freedom. A different experimental unit, test, transformation or multivariate model may change the answer. Low power remains a serious objection to any conclusion of similarity.

Do not pool ages or measurements. Junctions were studied at 12 months in the transgenic model and 6 in knock-in, after little transgenic junction pathology at six months (Fig. S2). Western blot methods specify 12 and 9 months. The NADH section reports three images and ≥574 fibers per muscle per genotype. It does not give a mouse key. The separate AR immunostaining comparison specifies one animal of each model. We did not assign the junction mouse count to Fig. 8.

## P61d–f · Reporting problems and usable distribution information

**P61d, reporting flag.** For one empirical distribution, the absolute distance from mean to median cannot exceed its SD. By the one-sided variance inequality, a larger distance would put less than half the mass on that side. Using a sample SD is conservative. Among 144 summaries with medians, five fail even allowing half a unit of rounding in the last digit.

* Additional file 1 Table 1 p. 16, soleus AChR compactness, first comparison, medians printed 5430 and 5647. Another SD in GA appears as 01046. Suspect decimal formatting. On p. 15 the repeated lower header on the right says NTg/Tg under a Wildtype vs Knock-In heading. We used the top heading and figure order.
* Table 2 p. 17, NADH intensity medians .004336 and .00354 in TA non-transgenic and transgenic and .1107 in transgenic soleus. Even generous rounded distances are 1.025, 2.152 and 17.90 SDs. All three lie outside a wide graphical median check. Fig. 8G and L support the *directions* described in the text. Do not impute replacement values. Different aggregation across columns, typographic or paste errors could explain the inconsistencies. We found no evidence here that resolves their origin.

**P61e, distribution check.** Five of six area contrasts force a greater than even chance of a smaller model fiber under the bin assumptions. Knock-in soleus remains ambiguous. For knock-in GA intensity (8C, Table 2 p. 18) the reported mean falls and the median rises. The cumulative curves cross. The higher-value probability spans .457–.654 including within-bin order and reading uncertainty. An unqualified uniform upward shift would be misleading. The reported Mann–Whitney test uses finer information than is available from the graph.

**P61f, cutpoints, post hoc.** At plotted labels below 1,600 µm² and at least .012 reciprocal intensity, transgenic TA has about 90.2% small and 66.2% high versus 6.9% and 35.0% in controls. The increase in the fraction satisfying both is at least 49.4 percentage points at reference calibration, 48.9 across settings and 39.9 with .03 additional uncertainty per probability. GA remains unresolved at this cut. These are *label* splits. They need not be the true boundaries. We also scanned all 2,697 non-endpoint cut pairs over six comparisons. Many highlight just one marginal change. There is no validated biological threshold. P61g removes the need to choose one.

[Weighting, algebra, limitations and rerun instructions](methods.md)

## Judgments as of Dec 18

| ID | Status and impact today | Confidence, use and ceiling |
|---|---|---|
| P61c | Conditional challenge · 6/10 | High for arithmetic, moderate for the assumed unit. Test interactions before ranking muscles. Up to 8 if mouse-linked data change the target choice. |
| P61d | Reporting flag · 4/10 | High for printed inconsistencies. Curators should flag the cells. Moderate for a formatting explanation. |
| P61e | Mixed · 4/10 | Moderate. Distinguish locations and examine the tail before describing a shift. |
| P61f | Exploratory · 4/10 | Moderate conditional on shared fiber weights, weak for generalization. Use as a proposed assay check. |
| P61g | Supported for plotted fibers · 5/10 | High for mathematics, moderate for digitization, low for mice. Up to 7 if a paired mouse study reproduces the muscle contrast and relates it to performance. |
| P61h | Mixed · 4/10 | High for the conditional bounds. Report both area and fiber weighting. |
| P61i | Scale sensitivity · 3/10 | High for arithmetic, very low for biochemical interpretation. Avoid inferring total capacity. |
| P61j | Negative check · 3/10 | Strong numerical evidence that small graph errors can explain SD gaps. Do not label the SDs erroneous from the plot. |

The questions followed an exploratory comparison of muscle types and sarcolipin. Recorded expectations preceded the individual computations, after reading the paper and in several cases inspecting the figures. All are exploratory. The tests reuse the same source. No additional independent animals were studied.
