# X12d–f · The trace runs in both directions

**18 December 2026 UTC · AI-assisted, preliminary.** [Predictions and W result](trace.md) · [Study, Fig. 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig7) · [Main decision](README.md)

**Do not use a few RNA markers to settle sample identity in this study.** The saline and treatment libraries contain rare bases resembling the dominant signal of the WT-labeled group. These are concentrated in genes much more abundant in the latter. A separate multi-strain study shows why this check alone cannot establish a source. The main reason to seek a specimen map remains the large discrepancy in the dominant RNA profiles.

## X12d · What happened in the other eight libraries?

**06:01 prediction, 06:25 matching rules, 06:26–06:30 results.** We inspected [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) GSM5813940–47, 750,000 additional read-2 records per library, the same interval as for W. The [first two small blocks](results/x12_pilot.csv) had given inconsistent results. The new six million reads are additional measurements from the same eight libraries.

Use the same 13 autosomes, [31-base rule and quality criteria](methods.md). At each position, first require ≥90% of the WT-labeled group (W) votes to be A/J-like. Define W-high genes from the deposited count matrix as in the [forecast](trace.md), requiring at least tenfold enrichment over the mean of the two other group means with 1 CPM added to both sides. The matrix includes the same experiment's expression information. This selection favors relatively shallow coverage in the other groups.

| Group | A/J-like observations in W-high genes | Other genes | Mean A/J fraction across W-high sites | Depth and chromosome matched comparison |
|---|---:|---:|---:|---:|
| D, saline label | **25/154** | 116/19,509 | **22.82%** at 103 sites | 1.66% |
| T, treatment label | **16/486** | 78/47,573 | **5.15%** at 240 sites | 0.34% |

**Counting check.** D has 19,393 reference bases and 116 A/J-like bases in other genes, plus two third bases. Third bases do not enter these fractions. D and T have no third-base votes at the supported W-high positions. The supported W-high observations span 21 and 13 genes respectively with at least one A/J-like vote. Each of the eight libraries separately shows a higher fraction in W-high genes, with just 2–11 such votes per library. Removing any one gene leaves unadjusted equal-site differences of at least 20.08 points in D and 4.07 in T. Measurements within genes, reads and libraries are dependent.

* **Coverage.** For each W-high position, average comparison positions at precisely the same depth in the same target group and chromosome. Allow reuse. All have matches. Also requiring W coverage in the same power-of-two bin retains 87/103 and 180/240 positions. The rates then are 22.99% vs 1.69% in D and 4.44% vs 0.39% in T. Some strata have only one comparison position.
* **Thresholds.** Without requiring W support there are 25/159 and 19/506, respectively. Requiring three or more W observations and ≥90% support gives 22/140 and 14/426. Applying [stricter genome specificity](trace.md) to the primary rule gives 25/146 and 13/436. Excluding hits closer than 30 bases to a read end gives 18/110 and 10/348. The independent X01 neural panel has little support, only 1/22 and 0/44.
* **External checks.** Under the same W support rule, the [GSE166655](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166655) and [GSE185977](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185977) muscle prefixes together have 0/162 in W-high genes and 6/18,045 elsewhere. One C57BL/6J hippocampus in [GSE278035](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278035) has 0/151. Tissue, platform and read depth differ.
* **Counterexample.** Two C57BL/6J quadriceps in [GSE260764](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260764) have **13/42** in W-high genes versus 145/3,203 elsewhere. All 13 come from SRR28212674, the [earlier calibration failure](README.md). A post hoc check found 8/19 in genes with highest atlas expression in liver, versus 0/29 in D and 1/58 in T in this subset. Outside that class the diet sample pair still has 5/23. Only one of the twelve positive diet positions also has a positive T observation, none D. Different coverage limits this comparison. The same expression-based screen can pick up different patterns.

[All comparisons](results/x12_reciprocal.csv) · [Matching](results/x12_match.csv) · [Gene removal](results/x12_deletion.csv) · [W-high genes](results/x12_high_genes.csv) · [Diet comparison](results/x12_diet.csv) · [Positive genes](results/x12_diet_positive.csv)

**Current impact 6/10** for this quality-control decision, shared with X12b. High confidence in the contrast under the stated definitions. Low confidence in any source assignment. Cross-library reads, other tissues, genetic differences and assay or sequence artifacts could contribute. The selection of genes uses information from the same study. The checks do not validate a general contamination classifier, establish which samples were processed, or establish a treatment effect.

## X12e · Does the earlier scale predict the number of muscle votes?

The [40-gene model](amount.md) gave a W/D multiplier of 0.001896 in the count matrix. Applying it to D reference counts and multiplying by 4/3 for exposure predicts 60.9 W reference observations among ≥10-fold muscle markers and 48.5 in the classic eleven, versus **50 and 36 observed**. Scaling T alone predicts 28.1 and 23.5, using 0.005140 and 4/5. D is closer for the first and they are similar for the second. These are rough predictions near the right order of magnitude. Different relative capture in counts and read fragments, unobserved components, post hoc marker sets and reuse of libraries preclude an exact fraction estimate. [Full scale check](results/x12_scale_check.csv)

## X12f · Could the same records simply have been counted twice?

**06:07 prediction, W 06:13, all groups 06:33.** The nine million cluster locations are all distinct. Every fragment was on the same instrument, run, flow cell and lane, across tiles 1109–1120. The two implementations agree on all 241,578 qualifying position observations in 219,250 reads, including the six earlier excluded chromosomes. The counts were checked against finished files after an interrupted comparison during a rebuild.

Among the 13 autosomes, the 50 W reference-like observations in ≥10-fold muscle genes come from 48 distinct reads and 48 distinct sequences. Of those sequences, 31 also occur in D, 17 in T, **32 in either**. Of 141 D and 107 T reads with A/J-like bases, 27 and 11 respectively have an entire 151-base sequence also present among W marker reads. Fastq comparisons use exact same-orientation sequence hashes. Abundant genes have limited possible read start positions. The same sequence appearing in another cluster need not be a copied molecule. Distinct coordinates do not rule out misassigned reads, optical neighbors, handling effects or earlier mixing.

[Counts](results/x12_reads.csv) · [Tiles](results/x12_tiles.csv) · [Sequence recurrence](results/x12_duplicates.csv). **Current impact 4/10**, high confidence in agreement and distinct coordinates. A curator can rule out duplicating the same cluster records as an explanation for the trace within this window. Data from unrelated libraries sharing the sequencing run and a verified specimen key could help separate sources.

## Reproduction

Complete [X12b–c](trace.md) first. Run these steps **in sequence** using the same caches. The first program verifies the [eight further prefixes](extended_DT.tsv), including each earlier prefix hash. The two tracking commands independently rescan the W and D/T blocks using string lookups. Use the new directory for temporary digests and coordinates. Keep these scratch files local. Only aggregate checks are included here.

```sh
python3 -B src/reciprocal.py /path/to/cache /path/to/scratch /path/to/reciprocal-results
python3 -B src/liver.py /path/to/cache /path/to/scratch /path/to/reciprocal-results
python3 -B src/track.py /path/to/cache /path/to/scratch /path/to/tracks W
python3 -B src/track.py /path/to/cache /path/to/scratch /path/to/tracks DT
python3 -B src/clusters.py /path/to/scratch /path/to/cache /path/to/tracks /path/to/reciprocal-results
```

[Comparison](src/reciprocal.py) · [Liver check](src/liver.py) · [Independent matcher](src/track.py) · [Coordinate and digest checks](src/clusters.py)
