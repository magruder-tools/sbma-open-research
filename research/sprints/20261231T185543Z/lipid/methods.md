# From four graphs to two questions

[Results](README.md) · [Source hashes](sources.tsv) · [Reading code](read_panels.py) · [Compatibility search](align.py) · [Statistics](check.py)

### Reading the panels

The main paper's Statistical Analysis section specifies absolute S1P change as follow-up minus baseline. Fig. 5C and Supplementary Fig. 3C use the Pearson symbol r. Table 1 reports FVC as percent predicted, so a change is in percentage points. Subscripts 0 and 1 denote the first and last visit.

Use the embedded CMYK JPEGs on page 8 of the paper (Fig. 5) and page 1 of its third supplementary PDF (Fig. S3). Fit a linear axis to grid-line centers. Locate colored disks by cross-correlating a thresholded red-minus-blue channel with a positive disk and a narrow negative annulus, suppressing duplicate nearby maxima. Round FVC to the nearest integer. Both the repeated FVC multisets and group means and sample SDs agree with the table to its printed precision, allowing rounding at a half unit in the last printed place. The four re-read correlations differ from the printed values by less than 0.0021. The 35, 40, 45 and 50 chroma thresholds agree closely. Stricter thresholds of 55 and 60 split a marker cluster and fail the count check. These are algorithm checks, not four independent replications.

### Which observations can be paired?

| Plot | x | y |
| --- | --- | --- |
| A · S3C left | S0 | F0 |
| B · S3C right | S1 | F0 |
| C · 5C left | S1 | F1 |
| D · 5C right | S1 − S0 | F1 |

Assume the colors refer to the same two groups at both visits. Within a visit the measured FVC observations are assumed identical between the two side-by-side graphs. Preserve all possible orderings of tied scores. Allow up to the full group size when combining visits, so a value in B can be absent from C and vice versa. Never couple to demographic data or another paper.

For horizontal readings a, b, c, d and error cap e in ng/mL, a compatible shared S1 must lie simultaneously within e of b and c and within 2e of a + d. Because the sum of two intervals is an interval, this intersection test exactly checks feasibility for each proposed complete set under the stated axis bounds. Enumerate all compatible one-to-one arrangements. The remaining observations at either end are unpaired. This is a test of the graphs under explicit assumptions, without matching names or external records.

The nominal tolerance of ±5 ng/mL follows the [earlier ALSFRS-R analysis](../../../biomarker-cross-checks/METHODS.md). At ±0.5 no layout fits. At ±1, ±2, ±3 and ±5 there is a single solution at each tested value. At ±10 there are two. Even at ±20 all 12 solutions have 19 pairs. For each layout, use the plotted a or d directly to estimate the association of interest. Near the smallest viable tolerance the plotted centers themselves need not satisfy every equation exactly.

### Bounds and independent arithmetic

Keep FVC fixed. Perturb each horizontal coordinate by at most e. The unnormalized covariance with y can move by at most e times the sum of absolute centered y values. The Euclidean norm of centered x can change by at most e times the square root of sample size. Combine numerator and positive denominator extremes over every layout. These are conservative outer limits, allowing error combinations that may be mutually inconsistent. Under ±5, r for the two changes is between 0.385 and 0.461, and r for starting S1P versus FVC change is between −0.168 and −0.092 (rounded outward). At ±10 the respective limits widen to 0.246 to 0.502 and −0.211 to −0.047. These are conditional image-reading bounds. They do not address sampling uncertainty, missing outcomes, a misplaced dot, group errors, hidden observations, or variable rounding of FVC.

For the same 19 observations only, denote the covariance of the two axes of each panel by its letter. Then

    cov(S1 − S0, F1 − F0) = D − B + A
    cov(S0, F1 − F0)      = C − D − A

Using the four panels separately gives r ≈ 0.421 and −0.131. Direct estimates are 0.422 and −0.128. Small differences are expected from reading the same blood values from different axes. It would be incorrect to apply these identities to the four full panels when the observations differ.

### Scope

The biochemical feature emerged from metabolomic screening. The cohort is small, the grouping uses future deterioration and the variables were explored in multiple ways. Fisher intervals in the output use the usual transformed r and standard error 1/√(n−k−3) with k covariates. These are descriptive Gaussian reference intervals conditional on the reconstruction, without post-selection or multiplicity correction. Ranks use mean ranks for ties. Scale sensitivity uses the absolute change, percent change and log ratio of final to starting S1P. The range of estimates is more informative here than selecting the transformation that yields the smallest p-value.
