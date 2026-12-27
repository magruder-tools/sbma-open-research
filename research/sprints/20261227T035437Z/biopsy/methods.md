# H1–H3 · How to check the charts

[Interpretation](README.md) · [Earlier treatment review](../../../treatment-evidence/) · [Dated question](forecast.md)

## What was available on 27 December 2026

1. [ClinicalTrials.gov, NCT05517603](https://clinicaltrials.gov/study/NCT05517603), record updated August 15, 2024. AnnJi Pharmaceutical, JM17-201-201. Actual enrollment 25. See Study Overview, Study Design, Outcome Measures and eligibility criterion 5. The registry describes a randomized, double-blind study. Its current outcome list names safety, pharmacokinetics and change in muscle mAR. A summary field cannot establish the statistical plan, any protocol amendments or whether every scheduled sample was obtained.
2. [AnnJi, May 21, 2025](https://www.ajpharm.com/news/index/2/148), introduction, clinical measures, mutant receptor, RNA sequencing and conclusion. The release identifies NCT05517603 and describes 3:1 allocation. This is a design ratio. The later slide's 17 and eight are the participant counts used here. The Traditional Chinese phrases “總蛋白萃取” and “核內蛋白集中萃取” distinguish extraction of total protein and enrichment for nuclear proteins. “總mAR量在兩組間未見顯著差異” states that the two groups showed no significant difference in total mAR. No total-protein estimate with interval appears there.
3. [AnnJi, April 8, 2026](https://www.ajpharm.com/uploads/ckeditor/files/2026-04-08_170612_704.pdf#page=13), slides 13, 14 and 15. The slides present nuclear-enriched receptor, CK and functional endpoints. Slide 15 also gives least squares mean percentage differences. Our calculation uses the **left** chart's counts. A change in absolute units, a percent change, a threshold crossing and a treatment contrast have different meanings. The 73% walk figure equals 11 of the 15 people on the favorable side who took AJ201. The within-group figures are 11/17 and 4/6.
4. [AnnJi, October 15, 2026](https://www.ajpharm.com/uploads/ckeditor/files/2026-10-15_161109_486.pdf#page=13), PDF page 13, printed slide 14. **Prediction only partly testable.** This shows 53% vs 17% with a greater-than-50% label. The 53% could be 8/15 or 9/17 after rounding to whole percent, with at most 17 treated participants. The 17% can only be 1/6 with at most eight controls. The later chart is compatible with the April counts but does not recover the denominator independently. No joint table linking receptor and function or explanation of the two placebo observations was found in these three sponsor sources. All describe the same early trial. The later presentation's P = .007 is on the **CK** panel.
5. The April and October slides juxtapose mean changes in treated participants at 12 weeks with a six-month natural history comparison. [Huggett et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11666247/), Results around Fig. 1 and eFigure 1A, do report −17.8 m on the walk and −1.2 points on SBMAFRS at six months. The annual estimates in the same paper are −25.4 m and −1.5 points. One cannot assume fixed six-month losses or subtract those numbers from the treatment group's 12-week changes to infer benefit. The appropriate comparator is the concurrent randomized placebo group at the same visit and on the same scale.
6. The [phase 3 study, NCT07968662](https://clinicaltrials.gov/study/NCT07968662#outcome-measures), lists week-52 SBMAFRS change as primary. These early classifications cannot predict the result of that comparison.

## Extraction and reproducibility

[Chart reader](extract.py) uses the April file whose SHA-256 is checked in the script. Embedded images on pages 13 and 15 are 510 × 817 and 1,017 × 797 pixels. The first is rotated in the slide. On the native rasters, find continuous blue and green runs separated by the black outlines. Detect the orange boundary independently of color counts. Restrict the first scan to the bar area because the uncropped first chart also has a colored legend. Each of the six lanes returns the same counts from 15 different combinations of scan position and color separation. Visual inspection of the rendered slides agrees with the totals and printed labels. No claim of numerical rank is made for the order of colored segments within sides of a bar.

[Bounds](bounds.py) enumerate every feasible 2 × 2 integer table and every assignment of six placebo labels to 23 distinct ranks. With group sizes a and b on a roster of size n, the intersection ranges from max(0, a + b − n) to min(a, b). An unplotted outcome in a placebo participant is neither favorable nor unfavorable for purposes of these intersection bounds. The separate full-roster **rate** bounds assign the two unavailable outcomes to either extreme. No records or identities are reconstructed. Favorable markers and favorable function denote the sponsor-defined sides of a threshold. A smaller decrease in mAR need not mean a worsening.

A descriptive calibration for the top-five statement follows from the same enumeration. If 17 of the 23 plotted ranks received treated labels uniformly at random, the fraction with all five highest treated and at least nine treated among the highest ten is (C(13,6) + 5 × C(13,5)) / C(23,6) = 8,151 / 100,947, about 8.1%. The top five are necessarily in the highest ten when the same reduction is ranked and thresholded. Selection into the chart, ties and the choice of statistics are unresolved. This post hoc reference is **not** a randomization test of the registered outcome.

Tested using Python 3.12.14, PyMuPDF 1.26.6, Pillow 13.0.0 and Poppler for visual checks. Download the April investor PDF locally as `investor.pdf`. Run from this folder with assertions enabled.

```sh
python3 extract.py investor.pdf calculated
python3 bounds.py calculated
diff -r results calculated
```

[Counts](results/bars.csv) · [Rate differences](results/contrasts.csv) · [Agreement](results/pairs.csv) · [Joint margins](results/joint.csv) · [Pairwise ranks](results/rank_bounds.csv)

## Review record

A separate reader confirmed the 9/17 and 1/6 chart counts and the threshold wording issue. An independent mathematical review agreed on 50–94 but initially removed two of the six plotted controls and treated overlap of the top-five and threshold groups as free. Those assumptions are incompatible with the question. The expanded roster is 25, and the same reduction defines both rankings. A second calculation corrected the roster but retained extraneous overlap cases. The enumeration above and direct combinatorics resolve both. A separate review of the functional margins agreed on the 6–9 CK-plus-mAR count and 0–9 range for those two markers jointly with favorable SBMAFRS. These are checks on descriptive arithmetic, without new clinical data.
