# Check two gene labels before interpreting the mouse treatment study

**P63d · 18 December 2026, 19:16–19:20 UTC · Preliminary, AI-assisted figure check**  
[Study, Fig. 5D](https://pmc.ncbi.nlm.nih.gov/articles/PMC13031173/#f5) · [Publication](https://doi.org/10.1093/hmg/ddaf074) · [Independent calculation from the displayed figure](compare.py)

**For researchers assessing the molecular response to SERCA activation in SBMA mice.** Set aside the separate ATP2A1 and Casq1 treatment readouts in this panel until the source table or plotting file is available. The two groups of plotted results are visually almost indistinguishable, including the positions of dispersed points across treatments. There is no basis here for identifying which measurement is shown or how the display came about. The Casq2 result, grip measurements and histology are separate questions.

## Observation and check

Gromova et al. (2025), p. 1245, Fig. 5D, show five quadriceps RNA readouts after vehicle, CDN1163 or reldesemtiv. Both ATP2A1 and Casq1 assays are separately listed in the Methods on p. 1248. These are different calcium-handling genes. They can be biologically correlated, the controls can be normalized to a common mean, and all five groups use the same plotting template. The unusual feature is the alignment of the individual **visible marks**, beyond the mean heights.

This was noticed visually before calculation. We obtained the same embedded 2000 × 1176 figure from [Europe PMC, PDF p. 8](https://europepmc.org/articles/PMC13031173?pdf=render#page=8) and [eScholarship, PDF p. 9](https://escholarship.org/content/qt4rd6z4v0/qt4rd6z4v0.pdf#page=9). These are copies of one source. No original assay values were used.

* Using the within-figure spacing of 112.7 pixels with no vertical adjustment, compare all ten gene pairs. At a grayscale threshold of 60 on a 0–255 scale, the detector isolated 8 point-like marks for ATP2A1 and 10 for Casq1. All **8** in the first group align with a mark in the second within **0.24 pixel** between estimated centers. No other pair has more than one such match within 1 pixel. Thresholds 105 and 135 retain six isolated matches each within 0.37 pixel. Marks touching another mark, a bar or a line are easily lost. These counts are not sample sizes.
* Check whole plotting regions, excluding labels and common bar bases. The correlation between grayscale pixel values for this pair is **.9976**, compared with **.446 to .861** for the other pairs. Mean absolute grayscale difference 2.5 points vs 13.7–42.0. The lower resolution PMC image also gives the highest correlation for this pair (.989 vs at most .884). Compression and interpolation matter. These are descriptive comparisons without a probability model.
* We found no linked correction in the PubMed/Europe PMC and Crossref records checked here. Supplement downloads linked from PMC did not return usable supplementary files in our environment. The listed extended workbooks are described as RNA sequencing and enrichment analyses. [GSE296707](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296707) is a different comparison of dissected diaphragm samples. It cannot verify these two treated quadriceps PCR readouts.

**Decision and confidence.** 5/10 for evidence extraction. High confidence in the geometry of this version. An ordinary plotting or export issue could produce this pattern, and the source measurements may differ. The smallest useful resolution is separate normalized summaries and the two plotted data columns with their labels. No conclusion about laboratory conduct or the validity of other results follows.

## Reproduce

Run from this directory with Python 3.12, PyMuPDF, Pillow, requests, NumPy and SciPy. The script checks the page number and the embedded image hash. If an online version changes, review the new file separately. No paper or source image is redistributed.

```sh
python -B compare.py inputs --fetch
```

[compare.py](compare.py) uses four-connected components of the dark pixels, bounding dimensions 4–8 pixels on each side and area 16–49 pixels. Correspondence uses a one-to-one assignment minimizing capped distances. It also compares 99 × 244 pixel strips with linear interpolation using a fixed horizontal origin and step across all genes. Those strips include bars with a shared format, so the point check is the more informative test.
