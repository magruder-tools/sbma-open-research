# Which fibers and measurements entered the comparison?

**P62a–f · 18 December 2026, 19:14 UTC · AI-assisted, preliminary**  
[Results and implications](README.md) · [Study](https://doi.org/10.1038/s41467-025-56896-6) · [Supplement links](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839989/) · [Authors' data repository, fixed version](https://github.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/tree/27775ef6584276ac6ef5508c19a1015ba5063602/data-raw)

## P62d · Three reasons to audit the denominators

**1. Participants and samples.** The abstract reports ten men and two women in transcriptomics. Methods under “1000 fiber transcriptomics” report twelve men and two women. We used the 14 different study keys in Supplementary Data 28 and the 14 paired profiles in Data 9. Each person contributed on three days with placebo or H1 or H2 antagonism. The protein study involved five different men. Repeated visits and individual fibers within a person cannot add independent participants. Neither the separate myopathy comparison in the paper nor its controls are part of these estimates.

**2. Raw versus processed RNA.** Data 1, cells A1:ALL28871, has 999 measurement columns and 46 rows with no measurements. The abstract describes 1,050 fibers. Data 3 contains 7,418 rows × 925 columns. Only 886 retained keys have exact counterparts in Data 1. All 39 absent keys occur under one participant label. Across 7,384 comparable exact row names and 886 columns, counts agree exactly. This includes both myosin and target genes. The repository filtered CSV and Data 3 agree for 7,407 exact names across **all 925** columns. Some gene labels in Excel have been formatted as dates. No gene identities were guessed. All 729 pure labels from the repository agree with the dominant raw myosin isoform. Our reclassification avoids reliance on identical numeric scaling in different exports. Excluding the participant without complete raw coverage leaves the opposing IIx vs IIa directions intact in 10 of 10.

**3. Protein availability.** Data 2 and the repository raw table have 3,009 rows × 1,038 samples. Across 2,976 unique shared labels and all columns, values agree within numeric tolerance (relative tolerance 10⁻⁷ and absolute tolerance 10⁻⁸) including missingness. Data 4 has 1,685 × 974. Five retained keys map to multiple raw columns after removing numeric suffixes. The primary raw sensitivity excludes those keys. Data 10, used for separate aggregate comparisons, has 2,983 rows. The [authors' Figure 1 code](https://github.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/blob/27775ef6584276ac6ef5508c19a1015ba5063602/R/figure_1/figure_1.R#L21-L31) keeps the first occurrence of duplicated gene names. Our raw audit drops all occurrences of any duplicate and all blank names, leaving 2,982.

The Methods paragraph beginning “Further data analysis” describes a 50% valid-value cutoff per sample followed by **30% valid** per protein. Among our 969 unambiguous columns, at least 70% of intensities are present for each of 1,683 exact retained names. If the five unmatched columns could take any measurements, 2,357–2,364 unique proteins would meet 30% valid, compared with 1,678–1,690 at 70%. A direct 50% sample filter on all 3,009 raw rows leaves 980 columns before resolving duplicates.

We then tested every one-to-one choice for the five ambiguous keys, **72 in all**. In Data 4, A1093 and A1127 are dates formatted as Sep-02 and Sep-07. Use those display strings only for row-set comparison. No 30% valid rule reconstructed the deposited set. Even the closest choice differed in 673 rows. **Five choices at 70% valid reconstructed the entire set**, four also passing the 50% sample screen for all selected columns. A [related Fig. 5 script](https://github.com/rmj822/human_skeletal_muscle_fiber_heterogeneity_beyond_myosin_heavy_chains/blob/27775ef6584276ac6ef5508c19a1015ba5063602/data/figure_5/data_loading_wrangling.R#L99-L187) filters on ≤30% **missing**, but starts with another file. Other filters or input versions remain possible. Check the processing script before reusing the Methods as a recipe.

The key choices have little bearing on the regulator result. Across all 72 choices, without fixing any particular mapping, median-scaled PLN gives a mean within-person correlation between −.363 and −.359, ATP2A1 between +.445 and +.461. All five people retain each observed sign. The upper bound allowing arbitrary missing PLN ranks stays below −.103. This sensitivity was added after the main analysis.

## Source rows and calculations

* Data 11, Excel rows 1369, 2642, 1767, 5901, 6207, give study slow relative to fast RNA estimates for SLN, ATP2A1, ATP2A2, CANX and PLN. Data 12, rows 27, 4, 2287, 2723, are the latter four proteins. We compared against Data 9 and 10 pairs on a fast minus slow scale. Original articles, supplementary data and repository are multiple views of the same study.
* Data 3 and 28 give counts and metadata. Classify by largest share among MYH7, MYH2 and MYH1 at a cutoff of .80, also .60 and .90. Require ≥1 or ≥3 fibers per state per person or matched block. Compare pooled counts and average log abundance per fiber. Use log₂(CPM + .5) for RNA, with the sum across the retained rows as denominator. For the sum of pumps add the offset once. The troponin sensitivity classifies by TNNT1 and TNNT3. The primary comparisons combine visits. The matched-visit analysis averages eligible paired differences within each person. The condition-specific analyses use P, H1 or H2 alone.
* Data 4 and 29 give processed log₂ intensities and metadata. Calculate myosin shares on the exponentiated scale. Use median log₂ intensities within class. The main protein table is quantile normalized, batch adjusted and imputed according to Methods. For available raw proteins, scale each fiber by the median of its observed intensities across rows with ≥70% coverage, recomputed on included columns. Also check unscaled intensities, detection, ratios and ranks residualized on mass spectrometry batch indicators.
* For each within-fast gradient require at least six fibers with varying values, with at least three distinct MYH1 shares. Average the correlations with equal weight per person. Assess RNA in [GSE200398](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200398) separately using standard partial rank correlations. Regress ranks of predictor and outcome on an intercept and measured fast percentage rank, optionally age rank, then correlate residuals. The main estimates use CPM with .5 added before taking logs. Using zero offset gives −.674 for SLN/ATP2A1. This is the same series as [P61u](../reference.md).
* **Multiplicity.** We generated 6,480 RNA and 304 protein comparison rows including multiple markers, ratios, assignment rules and blocks. Many use overlapping people, some have no estimable interval. Also 73 aggregate comparisons, 162 retyping checks, 78 processed and 198 raw gradient summaries, 144 mixture scenarios, 192 whole-tissue checks and 12 missingness scenarios. All unadjusted t intervals, sign tests and exclusion ranges are descriptive. Consistency across related specifications is not independent confirmation. The two-sided exact sign P for five agreeing people is .0625.

## P62c · Mixture bound

Let x and y be the SLN and ATP2A1 CPM profiles, respectively, and a and b be arbitrary initial and final nonnegative weights summing to one each. Maximize (x·b)/(x·a) subject to y·b ≤ r(y·a). Divide both weight vectors by x·a. Now the initial SLN sum equals 1 and the two weight sums are equal, so the optimization is linear. For a limit on the fraction moved use the maximum gain in mass over all subsets of states, equal to half the sum of absolute weight changes. An optional constraint keeps the slow share from decreasing. Without either extra constraint, a vertex has at most three nonzero weights. [states.py](states.py) verifies every unrestricted result against enumeration of pure mixtures and all mixed edges. These are deterministic scenarios for the measured RNA profiles. None is an uncertainty limit on protein responses.

## P62f · Worst case for the 42 missing PLN measurements

At fixed predictor ranks, let u be their centered values. To maximize a Spearman correlation, allocate unobserved responses in order of increasing u, since swapping any reversed pair increases the numerator. Keep measured responses in measured order. For each prefix containing i measured and j missing responses, the best numerator is the larger of the best one-shorter prefixes plus (i+j) times the u of the item just added. Initialize with zero. The denominator is fixed by predictor ranks and the variance of a permutation of 1 to n. For the lower bound negate u and negate the maximum. There were no ties in measured PLN. The method assumes distinct completed response ranks and holds the measured normalization factors fixed. It also works with tied predictor ranks. [missing.py](missing.py) checks both unrestricted and all-missing-below-observed versions against exhaustive completions of small simulated examples of sizes four to seven. These are bounds on the eligible fibers only.

## Reproduce

Use the full sprint tree. Run from this directory with Python 3.12, NumPy 2.5.5, pandas 2.2.3, SciPy 1.17.0, openpyxl 3.1.5 and R 4.5 with data.table. Keep downloaded files and participant-level data local. The acquisition functions verify SHA-256 against [inputs.py](inputs.py), [audit.py](audit.py), [fibers_human.py](../fibers_human.py) and the [gene table manifest](../../muscle/data.csv).

```sh
mkdir -p cache
python -B ../../muscle/acquire.py cache hum
python -B typed.py inputs results --fetch
python -B states.py inputs results
python -B audit.py inputs results --fetch
python -B missing.py inputs results
python -B keys.py inputs
python -B ../fibers_human.py inputs cache bulkresults --fetch
python -B whole.py inputs cache results
Rscript crosscheck.R inputs results
python -B figure.py results out.svg
```

A second Python run from the same sources reproduced all 13 CSV files and the figure byte for byte. The independent R implementation starts from the authors' CSVs and checks 15 within-person contrasts and 9 gradients against the Python results. All passed. It does not validate the clinical interpretation. The additional 72-way key check prints ranges directly.
