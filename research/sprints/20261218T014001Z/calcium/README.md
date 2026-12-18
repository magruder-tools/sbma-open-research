# Four measured values, five plotted points and a human sarcolipin lead

**P61k–n · 18 December 2026, 18:16–18:27 UTC · AI-assisted, preliminary**  
[Primary publication](https://doi.org/10.1038/s41467-023-36185-w) · [Full article and attachments](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902403/) · [Earlier version](https://doi.org/10.21203/rs.3.rs-1261384/v1) · [Related mouse contrasts](../aldehyde/mouse.md)

**What to use today.** Keep the direction of higher measured sarcolipin (SLN) in one small human SBMA biopsy comparison. The deposited test and the graphic use different apparent counts. Use the four-versus-four source values for checking the published P, keep the plotted comparison separate, and obtain a lane and normalization reconciliation before quoting a precise effect. Lower SERCA1 in the same figure makes simultaneous measurement in the same muscle fibers particularly informative. The groups and loading controls can differ between proteins.

[How much can a change in fiber composition explain? P61o–s](mixture.md) · [Unknown sample overlap](bounds.md)

## P61k · The statistic can be reproduced

Marchioretti et al., Nature Communications 2023, Fig. 8a, PDF p. 13. In the Source Data ZIP, open **Raw data - Marchioretti et al.xlsx**, sheet **Figure 8a**, columns B and C, rows 2–6. Four control and four patient cells are numeric. C2 describes an unquantifiable reference lane. The figure legend says four per group.

* All 16 cross-group comparisons of the measured values favor higher SLN in SBMA. The arithmetic means are .2513 versus 1.2936 on the deposited scale, a ratio of 5.15. Student t(6) = 4.087, two-sided P = .00645, reproducing .0065 in the publication. Welch P = .0241. Exact two-sided absolute differences in means or mean ranks give 2 of 70 allocations, P = .0286, if labels are exchangeable. These are observational groups. The calculation supplies no randomization.
* The final PDF contains four control dots and **five patient dots**. The four higher patient dots agree with the four source measurements to within .004. The fifth coincides in height with one control dot at drawing precision. Its origin is unknown. Crucially the midpoint and half-distance of the patient group error caps, 1.09195 and .27982, match the five plotted dots' mean 1.09196 and SEM .27990. A decorative mark alone would leave the error bars unexplained.
* Treating all plotted marks as observations **only to check the graph** gives Student P about .034. The ratio of graphical means is 4.36. There is no basis for assigning a mark to the unmeasured lane. With one additional patient observation of any strict rank, the probability of a higher patient measurement would be .80–1.00 and the exact two-sided mean-rank P .0159–.1905. This is a sensitivity to ordering. It does not bound the mean of a missing measurement.
* The caption describes scaling to a control of one and mean ± SEM. SLN controls average about .25 in both the graph and the workbook. Their displayed error half-width (.0794) is close to the sample SD, twice the SEM of the four dots. In the other nine groups the half-width matches the plotted SEM to within 0.6%. A common rescaling would preserve the ratio and t statistic.
* The earlier preprint, Fig. 3d p. 30 and caption p. 31, shows 5.1 for the human SLN comparison. This is close to the workbook ratio. The preprint describes calnexin generally. The final paper explicitly specifies Ponceau S for SLN. These versions constitute one study.

## P61l · A selective result among five proteins

All five comparisons below are from the human source sheet. Values are rounded. Counts are measured entries, with control first. The final column enumerates all unrestricted allocations using the absolute difference of group mean ranks with midranks for ties.

| Marker | Excel rows | Counts | Ratio of means | Student P | Welch P | Exact rank P |
|---|---|---:|---:|---:|---:|---:|
| RYR1 | 12–17 | 5 / 6 | .645 | .0405 | .0355 | .126 |
| SERCA1 | 7–11 | 4 / 5 | .287 | .0140 | .0233 | .063 |
| CASQ | 23–27 | 4 / 5 | .078 | .0481 | .122 | .032 |
| SLN | 2–6 | 4 / 4 | 5.149 | .0065 | .0241 | .029 |
| PV | 18–22 | 3 / 5 | .296 | .0552 | .199 | .143 |

Holm adjustment within just these five contrasts leaves SLN at .0323 by Student, SERCA1 at .0560, and no result below .05 by Welch or exact ranks. This family is a sensitivity chosen for this panel among many tests. The small groups give weak leverage to choose a variance model. The individual orderings, units and exclusions are more useful here than counting significant tests.

**Reporting checks.** All five Student P values agree with the numbers printed on the main plot at the shown precision. The Results text includes parvalbumin (PV) among significant changes despite the numerical P of .055 and the paper's P < .05 rule. In the ZIP's **statistica summary.xlsx**, sheet **FIG 8**, B2:B6 say AR100Q 2M. Four t statistics in C2:C6 agree to rounding with the human source sheet. PV gives 2.374 on the sheet versus 2.343 in the summary, closer to 2.340 from the dots. An earlier analysis or labeling error could explain these differences.

The raw PV control cell B21 is marked as an outlier. A dark control lane lies outside the boxes in **uncropped file.pdf** p. 6. Page 7 shows separate outlined sets of four for SLN and Ponceau. The [reporting summary](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM6_ESM.pdf) p. 2 describes biological replicates and no exclusions. A nonquantifiable lane can be technical missingness. Whether a separate measured PV value was excluded, how, and at which step needs clarification.

[Supplementary information](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM1_ESM.pdf) p. 2, Table 1 lists seven controls and five patients. Fig. 8a and the RYR1 source rows include six patient entries. The sheets cannot establish a one-to-one link between lanes, tissue samples and people. Listed biopsy regions are quadriceps, mostly vastus lateralis in both groups. Methods p. 14 points to age and clinical status information that I could not find in that final table. The earlier supplement has additional columns. The available group summaries give no obvious large difference in anatomical region, but they cannot establish matching of the measured subsets. No identifiers or individual records are reproduced here.

## P61m · A human follow-up that did not confirm the mouse transcript result

The [public peer review](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902403.1/41467_2023_36185_MOESM2_ESM.pdf), PDF p. 19, answer to reviewer 3 major point 1, records an unsuccessful attempt to confirm changes in oxidative stress and mitochondrial transcripts in human muscle. The authors cite human variability and small fold changes and report removing those RT-PCR data. No numerical human estimates located in the preprint figures or the final source workbook for that comparison. This is a reported nonconfirmation, with unknown precision. It cannot rule out a metabolic difference and is a different assay from the protein measurements. On PDF p. 17 the response to a question about calnexin variability points to mouse Fig. 3d and shared gels. It does not resolve the human denominators.

## P61n · Does the visible direction depend entirely on Ponceau?

In the two regions enclosing four lanes apiece on p. 7 of the uncropped file, the displayed SLN band region is darker on the patient side before any Ponceau adjustment. We compared positive background-minus-grayscale contrast using printed group boxes, three horizontal insets, three vertical offsets, five backgrounds, four ways to limit the darkest pixels and mean or total contrast. All 360 correlated settings retain the same direction with and without dividing by Ponceau group contrast. For Ponceau alone 88 settings place the patient region higher. About 6–7% of pixels in one SLN region are near black versus none in the other. The uploaded JPEG display can be clipped or contrast-adjusted. Its darkness is **not quantitative densitometry**. This supports checking the signal in original linear exposures. It supplies no independent replication, confirmation of antibody specificity or biological fold estimate.

## Assessment and replay

* **P61k 6/10.** High confidence in workbook and plot arithmetic, moderate in the small-sample measured direction. Reassess the evidence table and prioritize paired SLN and SERCA measurements. Up to 8 for independent fiber-resolved human confirmation tied to physiology.
* **P61l 5/10.** High confidence the denominators and PV reporting warrant review. Low confidence in any particular explanation. Avoid treating all five markers as equally supported.
* **P61m 4/10.** High confidence in the reported attempt, low in what the unreported results exclude. Include a quantitative human transcript test in a replication.
* **P61n 4/10.** Moderate confidence in display direction only. Request region definitions, loading data and linear exposures before estimating a fold.

All are exploratory. The workbook count and statistical flexibility questions preceded the numerical comparisons. The extra-dot check was prompted by visual inspection. The group-region test was devised after seeing the uncropped display. The data, article, preprint, reviewer answers and graphics do not represent multiple replications. Publisher and PMC article PDFs were byte-identical. Crossref and Europe PMC title and core records connected the preprint to the article. No formal correction located in those checks as of Dec 18, 2026.

Run in this directory with Python 3.12, NumPy 2.5.5, pandas 2.2.3, SciPy 1.17.0, PyMuPDF (MuPDF 1.28.6), Pillow 13.0.0, pdfplumber 0.11.9 and openpyxl 3.1.5. R 4.5 with readxl. The first command retrieves the original article, supplements and source ZIP locally by pinned hashes. It emits aggregate comparisons only. Keep the source files in a local cache.

```sh
set -e
python -B report.py cache results --fetch
python -B geometry.py cache results
python -B contrast.py cache results
Rscript check.R cache results
```

[Report and statistics](report.py) · [Independent geometry check](geometry.py) · [Group contrast](contrast.py) · [Independent R workbook check](check.R). The second reader found 46 circles, one more than the numeric observations, and reproduced coordinates within .00011 plotted units. R verified the ten means and twenty P values. Do not match rows across assays or assume that nominal ranks represent diagnostic accuracy.


**Follow-up 18 Dec 19:15 UTC.** [P62](single/) suggests a specific design change. Include a continuous measure of fast myosin subtypes in addition to fast versus slow counts.
