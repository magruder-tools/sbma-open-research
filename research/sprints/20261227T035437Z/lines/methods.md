# From public files to the culture checks

[Interpretation](README.md) · [Fixed-list forecast](forecast.md) · [Image forecast](figure-plan.md) · [Split plan](split-plan.md) · [Deletion plan](stability-plan.md) · [Locus plan](locus-plan.md)

## Reproduction

Run from this directory with Python 3.12 and assertions enabled. We used NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, openpyxl 3.1.5, PyMuPDF 1.26.6, Pillow 13.0.0 and Matplotlib 3.10.8. Use private scratch space outside the repository. Public source links and content checksums are in [source.py](source.py), [other_inputs.tsv](../reversal/other_inputs.tsv) and [geometry.py](geometry.py). No newly obtained participant files are needed. Do not commit the downloaded files or library plots.

```sh
scratch="$(mktemp -d)"
mkdir -p "$scratch/out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 source.py "$scratch/data"
python3 quality.py "$scratch/data" "$scratch/qc" "$scratch/out"
python3 test_math.py
for module in image_check contrasts split stability loci
do
  python3 "$module.py" "$scratch/data" "$scratch/out" || exit 1
done
python3 verify_direct.py "$scratch/data" "$scratch/out"
python3 geometry.py "$scratch/ref" "$scratch/out"
python3 chart.py "$scratch/out"
diff -qr results "$scratch/out"
```

The last command compares text files. If any differ, check numerical precision and software versions. The stability step reruns normalization 6,561 times. A few minutes on a single core are expected. These scripts implement a descriptive model of the selected effects. The publication describes default DESeq2 settings, a Wald test and a Benjamini–Hochberg filter. Its model formula, treatment of line and complete control table are not present in the consulted workbook or methods. We do not reproduce its adjusted P values or assert that the authors treated the libraries as independent people.

## Source and model checks

* Read the two worksheets by position and verify the contrast names. Compare disease statistics across all 72 paired rows. Both lists have unique reported labels. Use stable identifiers including the workbook's suffixed symbols when present. The bare symbols HERC2P3 in Table 1 and PDE8B in both tables have multiple matches. For PDE8B the first match ENSG00000113231 has 2,551 counts across libraries, the other ENSG00000284762 has 92. Substitute the second or omit both in sensitivity checks.
* Use GEO descriptions to join library numbers to titles. The HT179 and HT180 control sources appear as H179 and H180 in the titles. Verify treatment against a separate characteristics field. The matrix contains 78,936 unique row identifiers and 24 nonnegative integer columns. Libraries total 27.9–41.2 million assigned counts. We cannot check read quality or library independence from these counts.
* For each library take the median of its count divided by the gene's geometric mean across all libraries, using strictly positive rows. Divide counts by that factor. Average log₂(normalized count + 0.5) over each triplicate, then weight lines equally. Use other offsets and log of the arithmetic mean as alternatives. Counts per million (CPM) have different units. A 0.5 CPM offset adds considerably more than half a normalized count in these libraries. The sensitivity grid deliberately includes that strong shrinkage of small values.
* On 28,190 genes with at least 24 total counts, center the log values by gene. Principal components 1 and 2 account for 21.4% and 14.3% of variation. All 24 libraries have their nearest neighbor from the same line, 18 from the same arm too. Within-arm dispersion differs across lines. No library was removed for this result. [Diagnostics](results/quality.csv)
* Treatment effects can be computed within lines and compared across groups. Disease membership is constant within a line. Its main effect cannot be estimated separately from a full set of line indicators. Even perfect separation of two paired changes from two others would give only six possible two-against-two assignments under line exchangeability. There is no population-level interaction test here.

## Reading the figure

Use the original PDF page 8, Figure 5 image at 1541 × 2291, and the web rendition at 733 × 1090. Row centers divide the distance between the midpoints of the top and bottom plot borders into 72 bins. Take channel medians in two horizontal bands, 12–22% and 29–39.5% of image width. The primary signal is distance in RGB space from white with the sign of red minus blue. Compare by rank and by sign. Treat row order as proposed in the workbook. Figure 5i itself has no row identifiers.

An initial outer-edge reading put the first and last samples on the border. Report the 70 non-black rows from that reading along with the full center reading, the interior 70 and moving just the edge samples one pixel inward. Check red minus blue alone. As a separate approximate scale comparison, interpolate by nearest color on the printed legend using 0 and ±5 ticks. With inset endpoints the PDF's median absolute discrepancy from T is **0.016 log₂**, versus **1.76** from D + T. The maximum intensity can saturate, and the two image resolutions have different rounding. Signed rank and color-bar estimates do not establish exact equality.

## Testing selection and overlap

[Split results](results/split.csv) number the primary analysis 0. Specifications 1–9 respectively change to separately normalized pairs, raw means ≥1 or ≥50, offsets 0.1 or 1, log of mean, vehicle difference alone, or CPM with offsets 0.01 or 0.5. A candidate must be expressed at the chosen mean across all six training libraries of **each** discovery line. Test lines do not enter that abundance filter. The separate-normalization run removes test information even from the training size factors. Each reported fraction uses all selected genes in that rotation. No pooling across the four overlapping tests.

The recurrence check has two implementations. One runs the four literal selections. The other requires every affected-control pair to agree on the disease direction and pass the thresholds. Agreement in both pairs of opposite corners implies a common direction, since both diagonal sums of baseline differences are equal. All label reversals and groupings are checked both ways, plus selected deletions. The [formula test](test_math.py) also compares a scalar and vectorized version of the 72-row rule on nine boundary examples and 131,072 small integer cases.

For the [geometry test](results/geometry_by_transcript.csv), take each possible contiguous stretch in a spliced transcript. Record its ordered genomic intervals in increasing genomic order. Deduplicate identical paths across isoforms before intersecting with the named neighbor. A one-base path counts exonic positions. The 151-base window corresponds to one full-length mate. The 250 and 300 spans illustrate contiguous coverage under hypothetical overlapping pairs. No insert distribution, error model or uniform sampling is assumed. Coordinate overlap can only flag a source of ambiguity. Paired alignments, strand information, splice support, abundance and mapping elsewhere can all change an actual assignment. The release-matched static annotation is a reference for the check. We have not verified that the authors used this exact annotation subset.

## Discrepancy during review

A blind arithmetic reviewer recovered both control counts, 36 and 25, but reported zero on the joint rule. The implementation reversed the required baseline orientation, used affected vehicle values for the exposed comparison and tested each affected line against the control mean instead of comparing group means. It also omitted the separate requirement for a favorable affected shift. A synthetic positive control caught the sign issue. The first attempt at repair did not use the corrected gap formula on the actual data.

We retained that failure in the audit. Repairing the scalar formula gave the same 26 genes as the main analysis. A separate [direct replay](verify_direct.py) recalculated size factors, grouped by GEO source rather than title, and matched every identifier and all four flags on 72 rows. The joint count falls to 25 when PDE8B is excluded. Independent code checks lower the risk of an arithmetic mistake. They do not add a biological replicate.
