# A small muscle signal has a different mouse strain signature

**X12b–f · GSE193539 · 18 December 2026 UTC · AI-assisted, preliminary.** [Prediction before the new reads](mixed.md) · [Main evidence](README.md) · [How we chose the positions](methods.md) · [Source report, Fig. 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig7)

**Look at which RNA carries the strain difference.** Detecting muscle genes in the four nominal wild-type quadriceps libraries (W) might reassure an analyst about the specimens. But the uncommon transcripts most characteristic of muscle carry a different strain signal from almost all of the rest. Even genuinely muscle-derived RNA in these files would give little reassurance about the dominant population. Keep the 674-gene rescue list out of target selection pending specimen and condition verification.

## X12b · The new read block met the site-weighted prediction

**05:58 UTC, rechecked 06:10.** In each of the four [WT-labeled libraries, GSM5813936–39](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539), we inspected read 2 for fragments 700,001–1,450,000 inclusive. These three million reads come from the same libraries as before, beyond the original marker searches. We restricted the analysis to the 13 autosomes where the previous W profile was richest in A/J-like bases. This was the test specified before opening the new block. The test uses base differences between two inbred mouse references, not unique identifiers of either strain.

| Gene set in W | Positions | Genes | Reference / two-base observations | Mean reference fraction across positions |
|---|---:|---:|---:|---:|
| All covered on the 13 autosomes | 11,752 | 3,135 | 195 / 62,241 | 0.54% |
| Broad expression in the 17-tissue atlas | 251 | 66 | 2 / 1,221 | 0.11% |
| Limb muscle ≥4× next tissue | 59 | 22 | 50 / 234 | 36.72% |
| Of these, 4 to <10× | 37 | 11 | 0 / 183 | 0% |
| Of these, ≥10× | 22 | 11 | 50 / 51 | 98.48% |
| Original eleven muscle markers | 15 | 6 | 36 / 36 | 100% |

The original comparison of ≥4× with broad gives a **36.61 percentage point gap**, at least 29.45 after omitting any one gene. Both groups exceed the minimum of 20 pooled positions. Individual library gaps range from 26.75 to 38.71 points. The criterion applied to the pooled result. Averaging genes equally gives 48.81 points. Pooling observations instead gives 21.20, falling below 20 on some gene omissions. Without quality filters the equal-position gap is 38.62 and with the additional read-edge exclusion it is 38.76 points. Several positions can come from one read. Genes, sites, blocks and overlapping sets are dependent. There is no binomial inference here.

**How easily could one sequence match two genes?** The [primary assembly](https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/dna/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz) and [GENCODE M25](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.transcripts.fa.gz) contain all 43,411 expected loci and genes. Excluding other exact matches to the flanking sequence retains 42,262. Excluding matches one substitution away in the flanks retains 41,060. The central base is ignored for finding competitors. These catalogs overlap the references used for selection.

The strict gap is **33.82 points across positions**, minimum 25.73 on omitting a gene. The strict pooled-observation gap is **18.50**. Among ≥10× markers 42 of 43 observations remain reference-like, now at 19 sites. Among the original eleven, all 28 observations at 12 remaining sites are reference-like. Alternative isoforms, unrepresented sequence, mixed backgrounds, allele-specific transcription and strain-dependent expression remain possible. Different loci are compared between gene sets. The [same-site cross-group evidence](README.md) addresses a separate objection.

[Group counts and filter variants](results/x12_w.csv) · [Omit-one-gene ranges](results/x12_difference.csv) · [Mapping checks](results/x12_mapping.csv) · [Gene-level contrasts](results/x12_genes.csv)

## X12c · A useful failure of the expression classifier

**05:59 prediction, 06:03–06:07 inspection.** The 10× threshold and finer cutoffs were examined after seeing which genes contributed to X12b. They are exploratory. At ≥20× there were 46 reference bases in 47, at ≥50× just one site, at ≥100× none. All 36 original-marker observations came from *Myh4, Acta1, Myl1, Ckm, Myh1* and *Neb*. Five of these six still contribute in the strict check.

In contrast, all **37** observations from the covered genes of the [earlier 75-gene muscle classifier](../comparator/results/panel.csv) carried the A/J-like base, as did all **600** observations from the neural classifier. Only five muscle-classifier genes contributed. *Dnajb5* and *Nos1* supplied 33 of the 37 observations. The five ranged from 0.53× to 5.21× next tissue in the [independent atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132040). Genes distinguishing one panel of samples need not be exclusive to muscle. A positive signal from one very specific marker and a broad classifier answer different questions.

**Decisions.** X12b current impact **6/10**, high confidence for these fractions, moderate for a distinct source component. X12c **5/10**, high for the counted votes and low for generalization of the cutoff. The decision overlaps M05 and X10. A laboratory or curator can check whether low-level muscle reads are being used to validate a tissue label. The traces cannot measure a percent of cells, show how any mixture arose or identify specimens. Resolve the sample key and compare independently processed aliquots before attempting quantitative correction.

## X12d–f · What would weaken a simple explanation?

* **X12d, 06:01.** In the saline (D) and treated (T) libraries, predict more A/J-like bases among W-high genes than elsewhere. W-high means (mean W CPM + 1) divided by (average of mean D and mean T CPM + 1) ≥10. Check W-supported positions, separate external markers and unrelated muscle. In a [pilot](results/x12_pilot.csv), initial R1 has 0/22 in D and 0/61 in T. The later 100,000 R2 fragments per library give 5/25 in D and 1/60 in T. Two other muscle series together give 0/169 in the initial block. The new D and T window uses the same 750,000 fragment interval as the W extension. Sparse counts or a single gene would weaken this prediction.
* **X12e, 06:07.** [Result and limitation](amount.md). After inspecting these genes, six striking W/D ratios (*Acta1, Ckm, Myh1, Myh4, Myl1, Pvalb*) fell between 0.00150 and 0.00178 to the shown precision. Predict D will fit the muscle signal better than T with scale 0.001–0.003 on genes ≥10× atlas-enriched and ≤1 CPM in the [MN1 reference](expression.md). Compare nonnegative mixtures, unrelated muscle, excluded and held-out genes and individual libraries. A similar fit to external muscle would weaken the source interpretation. Ratios use the deposited count matrix and its total column counts.
* **X12f, 06:07.** Check whether read identifiers point to the same physical clusters across files and whether minority marker reads recur as exact sequences. Absence of duplicate records cannot rule out cross-library reads.

## Rebuild X12b–c and the pilot

From the strain directory, first complete the [X10 preparation](methods.md). Pass its existing cache and scratch directory, then a new output directory. The script downloads additional [compressed prefixes](extended_W.tsv), checks their identity against the shorter downloads, and verifies [the two additional input files](../archive-check/results/inputs.tsv). On the first pass it streams the 806 MB primary assembly. The reference check can be repeated by running `src/refstream.py` with the absolute path to GENCODE M25 from the preparation scratch directory. A pre-existing `specific.tsv` must match the checked hash. Keep all caches and scratch files outside the source directory.

```sh
python3 -B src/extension.py /path/to/cache /path/to/scratch /path/to/extra-results
```

[Scanner](src/specific.cpp) · [Reference check](src/refstream.py) · [Comparison](src/extension.py). In the tables filter 2 is the primary quality rule from X10. Third bases here are tabulated only at sites with a usable two-base fraction. Sample means come from the original study groups, with no replacement labels. The symbol map excludes ambiguous symbols according to the original atlas lookup. Do not count the subset analyses as independent studies.
