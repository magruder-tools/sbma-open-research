# Technical note on the AR bands

[Interpretation](README.md) · [Protein question](plan.md) · [Ratio analysis plan](ratio-plan.md) · [Post hoc count plan](count-plan.md)

## Inputs and replay

The [open article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13669589/) supplies Fig. 1, the statistical convention (means with SEM), and its supplementary [S1A and S1B](https://pmc-oa-opendata.s3.amazonaws.com/PMC13669589.1/mmc1.docx). The Word file SHA-256 is `3ea8ab148ade38ed98bb417dbd8828eefe5dc6612601376c0de26a944fbbffcc`. We read the supplement visually. The source artwork is not included here. Use Python 3.12 with NumPy, Pillow (including WebP), and PyMuPDF. Run in this directory with a cache path outside the repository. Keep assertions enabled. Optional second argument gives a fresh output directory. Each script fetches its own required inputs if missing and checks hashes. No fabricated dots or inferred animal identifiers are stored.

```sh
python3 reference.py /tmp/short-ar
python3 figure.py /tmp/short-ar
python3 count.py /tmp/short-ar
```

[Reference inputs](references.tsv) are Ensembl releases 113 and 102. [reference.py](reference.py) finds the indicated translated products, compares the two mouse builds, independently translates both release 113 coding sequences and locates the second methionine. For each choice of global linear-gap alignment scores it checks the optimal score up to and after every possible partner or gap for that residue. A position is admissible only if the two scores plus that step equal the whole alignment optimum. Repeat after reversing the species roles. This does not estimate initiation probabilities or establish the sequence of any particular mouse.

## Pixel calibration and checks

* [figure.py](figure.py) uses PDF page 6, the embedded 1713 × 2148 image. GRID defines the zero, upper tick and tick value, then the x centers and y positions of the upper bar edge and SEM cap. Height is the zero coordinate minus the edge coordinate. SEM height is edge minus cap. Unit and readings are in [figure_means.csv](results/figure_means.csv). Panel-specific axes matter. For example, ratios reach 8 in E and 20 in F. The displayed values use Ponceau normalization for individual bands. The ordinate labels alone cannot establish a shared cross-panel standard.
* [count.py](count.py) checks both this image and the separately encoded [1600 × 2007 WebP](https://pmc-oa-opendata.s3.amazonaws.com/PMC13669589.1/gr1.webp). They show the same underlying artwork. Each colored edge must begin within three PDF pixels of the chosen coordinate. For the eight A and R bars we also check the strongest dark horizontal line within five pixels of the upper cap over a 13-pixel width. All are within one equivalent pixel in both files. See [color.csv](results/color.csv). F's B values in spinal cord and brainstem rise only 6.5 and 3.5 pixels, so their relative uncertainties are large.
* Count open circles by local central brightness relative to a surrounding dark ring, followed by suppression of duplicate nearby detections. The count script uses a contrast threshold of 115, selected after inspecting scores and visually counting the plot. The weaker next candidate and weakest retained signal are in [count_fits.csv](results/count_fits.csv). This is a check of visible marks, not a validated automatic detector. A slightly different ring in the initial E analysis can move a center by one pixel. [Checks against E means and SEMs](results/checks.csv) all pass within two pixels, including the B bars. We did not count F's low B dots.
* [Fold tolerances](results/folds.csv) independently vary each *height* by 0, 1, 2, 3 or 5 pixels, truncating negative heights at zero. They do not cover assay noise, biological sampling, nonlinear transfer or panel-specific normalization. The [influence check](results/influence.csv) removes the largest displayed value in each set separately. It is not a proposal to discard a measurement. A change in R and a change in A need not come from the same mouse.

## Can a hidden fourth observation fit?

Let x₁,x₂,x₃ be three visible heights in pixels, M the plotted mean, C the cap height. If each symbol is one equally weighted value, a fourth value must equal 4M − Σx. Its unrestricted sign and position make this a generous test. The ordinary sample SEM would have to satisfy

```
SEM₄² = [Σ(xᵢ − M)² + (Σxᵢ − 3M)²] / 12
      = SEM₃² / 2 + (mean₃ − M)².
```

For example, in F spinal cord the three ratio heights average about 87.2 pixels, with SEM 42.2. The displayed mean and SEM are 86.5 and 42.5. At the displayed mean the extra value would have to be near the center, bringing the SEM down to about 29.8.

For every tolerance p, allow each x, M, and C to move **independently** by ±p. A common origin cancels. Maximize SEM₄ − (C−M). Lowering C maximizes this expression. The remaining expression is a norm of a linear map plus a linear term, hence convex and bounded above by its maximum on the 16 corners of the box. A negative maximum proves no solution under these assumptions. A nonnegative one is inconclusive. The test also checks the two formulas numerically against an explicit four-value sample.

| Knock-in graph | Three-dot SEM, px | Displayed SEM, px | Largest possible SEM₄ minus required SEM at ±3 px, PDF |
|---|---:|---:|---:|
| Spinal cord R | 42.19 | 42.50 | −5.08 |
| Brainstem R | 46.81 | 48.00 | −7.50 |
| Spinal cord A | 27.47 | 27.50 | −0.42 |
| Brainstem A | 51.33 | 51.50 | −7.64 |

[All bounds](results/fourth.csv) exclude an extra point in all four F graphs in both encodings at ±3. At ±4, three of four are excluded. At ±5, both brainstem graphs remain excluded. For the four corresponding E graphs, hide each visible dot in turn. The test never excludes the known four-point configuration at ±2 or wider (16 masks per encoding). The four E and three F marks themselves satisfy mean and cap within two pixels. This is inconsistent with an ordinary four-value summary of the visible F points plus one extra datum. Different weights, different subsets for points and summaries, transformed errors, or a different meaning of the dots would change the conclusion.

## Why an average ratio is sensitive to the weakest denominator

Define A as short-band signal divided by Ponceau, B as long-band signal divided by Ponceau and R as short divided by long. If the variables use matched specimens and compatible units, Aᵢ = BᵢRᵢ. For ordinary sample SEMs,

```
mean(A) − mean(B)mean(R) = (n−1) SEM(B) SEM(R) corr(B,R).
```

[Moment bounds](results/moment_bound.csv) first check whether the absolute left side could be small enough using independently perturbed means and SEM heights. No group fails at the central values. For E, n = 4, the implied correlations at the central readings are −0.89 in spinal cord and −0.96 in brainstem. Even at ±3 pixels, the conservative upper limits are −0.547 and −0.616 (rounded toward zero). This is mathematical coupling. Conditioning a ratio on its denominator does not establish biological regulation. For F, both n = 4 (caption) and n = 3 (visible A and R series) are shown conditionally. The number of valid B measurements is not known.

The [assignment check](results/dot_compatibility.csv) uses only E. Hold the R dots fixed and permute all four A and all four B dots, including positions with tied heights. For each assignment allow Aᵢ = k Bᵢ Rᵢ for a *single* k. Each interval triple requires k ≥ A_low/(B_high R_high) and k ≤ A_high/(B_low R_low), with no finite upper constraint from a zero lower product. Intersect all four intervals with the chosen scale range. Counts are feasible assignments under these necessary product constraints, not probabilities, and do not enforce the plotted means or errors again. At ±3 pixels, even these relaxed requirements force the largest R to coincide with the smallest B in every admissible assignment for both tissues. The high and low ranks themselves are separated at ±5 pixels. None of the calculations establishes a specific animal's identity or true band abundance.
