# Do identical fragments land near one another in different libraries?

**X12h–k · 18 December 2026 UTC · AI-assisted, preliminary.** [Why the samples matter](README.md) · [Earlier marker results](reciprocal.md) · [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539)

**Some of the rare RNA matches have a spatial pattern on the sequencing instrument.** The first study of whole paired reads found a smaller excess than predicted. The observed neighboring pairs involve only 0.0203% of the sampled fragments. This gives a reason to treat very rare signals cautiously while investigating the much larger tissue and strain disagreement separately.

These are overlapping technical checks of the same public mouse experiment. W, D and T are the labels wild type, saline AR100Q and treated AR100Q. The analysis cannot identify the original specimens or establish a specific mechanism of cross-library signal.

## X12h · Do repeated sequences alone show anything unusual?

**06:33 prediction, 06:35 result.** In the extended block, 32 of 48 W reads with reference bases at the most muscle-specific genes matched the full 151-base second read of a D or T fragment. After observing this count we predicted that limited possible read start sites could account for many matches.

Assign each read the lowest qualifying site ID for its allele and gene set on the same 13 autosomes. At each such anchor, pool candidate-source and recipient reads and randomly reassign the observed number of recipient labels. How many recipients have an identical sequence left in the source? If a sequence occurs m times, selecting j copies contributes j matches when j < m and zero when j = m. Weight this by the number of ways to select j of m, retain allocations with the required total recipient count and combine independent anchor distributions. The [exact calculation](src/recurrence.py) includes checks against direct enumeration.

| Recipient and marker | Comparator | Matches / recipient reads | Expected | Central 95% under random labels |
|---|---|---:|---:|---:|
| W reference bases, ≥10× limb markers | D or T | 32/48 | 31.44 | 25–37 |
| W reference bases, all | D or T | 45/188 | 57.60 | 48–67 |
| D A/J-like, all | W | 26/141 | 32.69 | 25–41 |
| T A/J-like, all | W | 11/107 | 18.46 | 12–25 |

The muscle subset looks ordinary on this test. Two broader sets have fewer matches than the reference distribution predicts. Sequence abundance, fragment positions, different RNA sources and library preparation can all violate random labeling. The single shared anchor requirement removes one match each in W and D compared with [X12f](reciprocal.md). This is a stricter criterion. [All results and both tails](results/x12_recurrence.csv)

## X12i · The position changes the interpretation

**06:35–06:37.** We first inspected distances after the sequence matches. The following analysis of position is post hoc. Require the same instrument, run, lane and tile, then both coordinate differences ≤2,500. Count each matching recipient once, even if there are several nearby partners. The first expectation uses all 750,000 sampled locations in the recipient library. The second uses its actual locations on the recipient tile. A source with many matching fragments gets many chances under both comparisons.

| Recipient and bases | Reads with a sequence match | Nearby | Expected anywhere | Expected with tile fixed |
|---|---:|---:|---:|---:|
| D A/J-like vs W | 26 | **12** | 0.086 | 0.386 |
| T A/J-like vs W | 11 | **2** | 0.037 | 0.087 |
| W reference-like vs D or T | 45 | **11** | 1.504 | 1.831 |

The 12 nearby D hits involve 12 genes across all three D runs. Just two lie within 100 units. [Location checks](results/x12_proximity.csv) include the tails under independent location draws. Those tails are sensitivity diagnostics. Shared sequence, fragment duplication, location dependence, imperfect exchangeability and multiple comparisons prevent a calibrated significance claim.

**Dropping every recipient read with a matching neighbor within 2,500** leaves 42/50 W reference votes in the ≥10× muscle markers and 23/25 D and 16/16 T W-like votes in the W-high, W-supported panel. These counts address exact neighbors that happened to be captured. They leave unmeasured pairs, partial matches, nonlocal read assignment and earlier mixing unresolved. [Remaining votes](results/x12_far.csv)

## X12j · A disjoint block with both ends available

**06:37 prediction, 06:39 result, 06:44–06:46 independent verification.** Before comparing paired reads we required at least ten close W-to-D/T pairs and at least five times the expectation conditional on tile. The first 100,000 fragments from each of the twelve libraries supplied 1.2 million pairs. Earlier analyses used single-end information from these records. This outcome is new. The fragments are disjoint from X12h–i.

Join both reads by run, record and instrument location. Match both 151-base ends exactly in the same orientation. Keep sequences occurring exactly twice across all twelve libraries. On each end require all bases called, no base above 45% and at least 60 distinct six-base words. This leaves 3,001 such repeated sequences crossing W and D/T, of which 2,104 occur twice on the same tile. For each same-tile match, hold one location fixed, count the fraction of actual positions within the specified square in the other library, then reverse and average. Omit the fixed location for within-library comparisons.

| Pairs from W and D/T | Observed | Expected on same tiles | Ratio |
|---|---:|---:|---:|
| **2,500 units, primary** | **122** | **49.70** | **2.45** |
| 1,000 | 52 | 8.26 | 6.29 |
| 500 | 35 | 2.09 | 16.78 |
| 100 | 5 | 0.090 | 55.85 |
| 5,000 | 268 | 181.25 | 1.48 |

**The fivefold prediction failed.** Removing the complexity screen gives 123 vs 50.17 at 2,500. The narrower distances are sensitivities. At 2,500 the D–W comparison contributes 77 vs 21.82, T–W 45 vs 27.89 and D–T 55 vs 55.73. Between different T libraries there are 82 vs 30.47 and between W libraries 37 vs 15.17. Within a single library, close pairs are very common. Shared preparation or local effects can produce dependence. Changing the distance after inspecting these results would change the question.

The 122 close pairs contain 244 of the 1.2 million fragments. This fraction depends on coverage, exact matching, frequency filtering and the chosen region. It does not estimate all misassigned reads or the rate of index swapping. [All distance checks](results/x12_pairs.csv) · [Every library pair](results/x12_runpairs.csv)

## What would distinguish technical explanations?

The [source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/) describes TruSeq Stranded mRNA and a NovaSeq 6000. See the Methods paragraph beginning with RNA extraction and each GEO sample's extraction field. [Picard MarkDuplicates](https://gatk.broadinstitute.org/hc/en-us/articles/360037438351-MarkDuplicates-Picard) discusses the default of 100 and suggests 2,500 for patterned flow cells. This is context checked after choosing these distances. We used raw sequence recurrence across files, not Picard's alignment-based duplicate calls.

[Costello et al., Table 1 and Fig. 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC5941783/#Tab1) demonstrate the relevance of sample-index swapping to RNA measurements. The reported 0.32 ± 0.02% for stranded mRNA is in the HiSeq X or 4000 column. Their NovaSeq entry for this library type has no data. There is no basis to import that quantitative rate. Nearby duplicated fragments, barcode assignment errors, shared insert pools, a common start-site distribution and sample handling deserve separate tests. Actual index layouts, unfiltered index combinations, library pools and the sample key would be more discriminating than additional selected genes.

**Impact now** is **4/10 for X12h**, **5/10 for X12i** and **4/10 for X12j**. High confidence in counts after repeats, moderate in a local technical contribution and low in a specific cause. This affects the weight a curator should give a rare marker. The findings do not resolve the underlying WT reference problem or establish a separate biological result.

**X12k · Prediction recorded 06:42 after the primary miss.** Three later windows of 100,000 fragments per library start after 150,000, 250,000 and 350,000 records. Use the same paired criteria within each window. At 500 expect at least fivefold W–D/T enrichment, at 2,500 expect a positive excess that could be smaller. Compare per-library-pair excess for D–W, T–W and D–T, in that predicted order. Check persistence of the ranking of all 66 between-library pairs before and after removing comparison-group means. This is a technical check in the same sequencing run.

## X12k · What persisted in 3.6 million additional fragments?

**06:55 UTC · Same-lane check, partly supported.** The 500-unit signal recurs, but different library pairs within a given group comparison show little reproducible ranking. Later windows compare separate sequences in the same data. These are neither independent biological samples nor a blinded test of the original distance.

| W with D or T | Unique pairs occurring twice | Within 500 | Expected | Within 2,500 | Expected |
|---|---:|---:|---:|---:|---:|
| First 100,000 per library | 3,001 | 35 | 2.09 | 122 | 49.70 |
| 150,001–250,000 | 2,873 | 27 | 1.79 | 122 | 42.26 |
| 250,001–350,000 | 2,604 | 17 | 1.60 | 74 | 38.37 |
| 350,001–450,000 | 3,089 | 21 | 1.71 | 114 | 41.02 |
| **Three later windows** | **8,566** | **65** | **5.09** | **310** | **121.64** |

These are complex sequence pairs with two occurrences in a window, one in each file. The last line sums windows. The same pair can qualify separately in multiple windows. All three later 500-unit ratios exceed five, as predicted. The 2,500-unit pooled ratio is 2.55, in line with the first block's weaker excess. The two cutoffs overlap.

At 500, later observed minus expected per possible cross-group library pair was **3.99 D–W** (50 − 2.07 over 12), **0.60 T–W** (15 − 3.02 over 20), **0.45 D–T** (13 − 6.22 over 15). The ordering held in aggregate. Over all 66 between-library pairs, the first vs later Spearman correlation of excess was 0.579. After subtracting each comparison group's mean separately by window it fell to 0.088. At 2,500, it went from 0.537 to 0.046. Differences between groups explain much of the apparent stability. Library pairs share libraries, windows and the same lane. Sparse events make within-group ranks noisy. Differential sequencing depth, insert complexity and batch can change the opportunity for identical fragments.

**Impact 5/10** for archive curators assessing rare markers. High confidence in the counts after independent code checks, moderate in a local technical component and low in its identity and scope. This neither diagnoses the cause of the much larger W discrepancy nor estimates a misassignment probability. Prioritize checking library barcodes and pooling over fitting a correction to these rates.

[All windows](results/x12_blocks.csv) · [All between-library comparisons](results/x12_blockpairs.csv) · [Correlation before and after centering](results/x12_stability.csv)

## Reproduction

Use the [earlier X12f scratch outputs and track files](reciprocal.md). The cache for the last two commands contains the original R1 and R2 prefixes in [reads.tsv](reads.tsv). Requires NumPy, pandas, SciPy and C++17 with zlib. The Python paired calculation retains the complete strings in memory. The independent C++ implementation uses exact matches and direct rectangle counts to check every observed cutoff and the 500- and 2,500-unit expectations across libraries. No sequences or coordinates are included in the tables.

```sh
python3 -B src/recurrence.py /path/to/scratch /path/to/tracks /path/to/spatial-results
python3 -B src/location.py /path/to/scratch /path/to/tracks /path/to/spatial-results
python3 -B src/paired.py /path/to/original-cache /path/to/spatial-results
python3 -B src/paired_check.py /path/to/original-cache
python3 -B src/laterpairs.py /path/to/original-cache /path/to/block-results
```

[Anchor distribution](src/recurrence.py) · [Location comparison](src/location.py) · [Pair analysis](src/paired.py) · [C++ check](src/direct.cpp) · [Verification wrapper](src/paired_check.py)

The [later-window script](src/laterpairs.py) extends the R1 prefix to 32 MiB using [verified ranges](src/paired_inputs.py) with the earlier [manifest](../archive-check/results/replication_ranges.tsv). Each 8 MiB segment passes its SHA-256 check. Separate direct C++ enumeration matched all three later windows under the same rules as the first.
