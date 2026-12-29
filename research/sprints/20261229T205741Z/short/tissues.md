# Why the AR45-associated junction can disappear in the same tissue specimen

**29 December 2026 · Public GTEx data.** [Interpretation](README.md) · [Paired prediction](paired-plan.md) · [Length prediction](length-plan.md) · [Details and sources](methods.md)

**A reusable check.** Compare the count distribution at the junction leaving exon 1b with the one entering it. They cross gaps of 74,233 and 22,073 bases respectively. In one common data resource a single supporting read can be reported at the shorter gap, while the longer one needs two. A ratio or an absence call based on those junctions can mislead precisely when RNA is sparse.

[Worked example](read-floors.md) · In the earlier data alone, changing one cutoff reverses which junction is found in more skeletal muscle samples. The same change leaves a large outgoing excess in two cardiac tissues.

## Holding the samples fixed

The [earlier and later Snaptron GTEx compilations](https://snaptron.cs.jhu.edu/data.html) are based on recount2 and recount3. At first, 66/475 skeletal muscle libraries supported the outgoing junction in the older compilation versus 27/881 in the newer one. We then matched unique sample identifiers with identical tissue labels. Restricting to **474 shared skeletal muscle samples** gives the following results. Matching by run accession independently yields the same outgoing counts.

| Reported support | Earlier | Later | In both | Earlier only | Later only |
|---|---:|---:|---:|---:|---:|
| 1b → 2, at least one | 66 | 16 | 16 | 50 | 0 |
| 1b → 2, at least two | 20 | 16 | 15 | 5 | 1 |
| 1b → 2, at least five | 2 | 1 | 1 | 1 | 0 |
| 1 → 1b, at least one | 21 | 25 | 21 | 0 | 4 |
| 1 → 2, at least one | 408 | 369 | 363 | 45 | 6 |
| 2 → 3, at least one | 437 | 439 | 436 | 1 | 3 |

The overlap among all samples positive in either compilation at the outgoing junction rises from **16/66 (24%)** with any support to **15/21 (71%)** with two or more. That higher fraction applies to fewer observations. At least 45 of the 50 earlier-only positive samples had just one supporting read in the earlier compilation. More specifically, 46 samples had exactly one and one of those had at least two later. Five earlier-only calls had two or more. Changes in alignments, counting and filters matter beyond the threshold. Neither compilation supplies ground truth. [Matched counts](results/matched.csv) · [Links by key](results/linkage.csv)

Among 270 matched **left ventricular** samples, the corresponding counts are 174 versus 138 for any support and 132 versus 138 for two or more, with 131 shared at the latter threshold. The contrast with skeletal muscle survives that check. Cervical spinal cord has only one versus zero positives in 76 shared libraries, with low direct-junction support in the full tissue collections. That cannot test a rare neuronal population. Heart and skeletal muscle expression of AR45 were already reported in [2005](https://pubmed.ncbi.nlm.nih.gov/15634333/). Heart is a useful positive comparison for junction visibility. These are mixed tissues and public reference samples, without an SBMA comparison. [Tissue totals](results/junctions.csv)

## A prediction that worked away from the receptor

The [recount3 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC8628444/) describes Monorail using STAR 2.7.3a without a supplied gene annotation, followed by aggregation of the reported splice-junction files. The [documented default](https://github.com/alexdobin/STAR/blob/2.7.3a/source/parametersDefault#L443-L446) and [source code](https://github.com/alexdobin/STAR/blob/2.7.3a/source/outputSJ.cpp#L63-L68) impose increasingly stringent support for long introns. STAR has an exception for junctions supplied to it as annotations. Snaptron’s later annotation flag does not show that a junction was provided to the aligner.

After observing the AR results, we [predicted the length thresholds](length-plan.md) in three other windows on chromosomes 1, 12 and X. We counted each nonzero sample–junction pair once per compilation, including all overlapping junctions. These observations are correlated. The two compilations have different sizes and filtering. No attempt was made to match their totals.

| Intron span, bases | Minimum from the rule | Newer positive cells | Below the rule, newer | Below the rule, older |
|---|---:|---:|---:|---:|
| Up to 50,000 | 1 | 263,133 | 0 | 0 |
| 50,001–100,000 | 2 | 786 | 0 | 244 |
| 100,001–200,000 | 3 | 249 | 0 | 1,690 |
| Over 200,000 | 4 | 108 | 0 | 24,887 |

There were **zero exceptions in 1,143 positive cells across 410 long junctions** in the newer data. Short junctions included 75,856 one-read observations. The longest singleton observed in the three new regions was 49,993 bases. Among the 11 long junctions reported by both compilations, there were zero exceptions in 28 newer cells versus 270 in 277 older cells. Shared junctions need not be supported in the same samples. The result strongly supports an operational lower limit in these summaries. It cannot identify the exact settings used in every run, show that missing reads truly existed or establish why individual observations disappeared.

[By interval](results/count_floors.csv) · [Combined](results/floor_totals.csv) · [Longest span](results/longest.csv) · [AR detail](results/AR_counts.csv)

## Different ways to read the tissue evidence

* In the [GTEx Portal](https://gtexportal.org/home/gene/AR), versions 8 and 10 both report median junction counts of 2 in left ventricle and 0 in skeletal muscle at 1b → 2, with 3 and 6 respectively at 1 → 2. Portal transcript summaries use **.2** in v8 and **.3** in v10. The same string without the suffix would join different models. The portal and recount releases reuse data and have different pipelines. [Portal results](results/portal.csv)
* In the [GTEx long-read release](https://storage.googleapis.com/adult-gtex/long-read-data/v9/long-read-RNA-seq/README.txt), the filtered FLAIR annotation includes a model beginning in 1b with the .2 identifier. Across 92 columns the .2 row has nonzero counts in 17 using FLAIR, 19 using GENCODE and 15 under both. This is supporting evidence for a compatible transcript structure. The FLAIR model does not include an incoming 1 → 1b junction. End truncation, model filtering, annotation support and quantification choices matter. The same full-length AR identifier has totals 2,280 and 54 in the two tables. Such a large discrepancy precludes casually calculating a short-to-long protein or transcript fraction. These summaries do not verify individual molecules or their intact starts. [Models](results/long_models.csv) · [Assignments](results/long_assignments.csv)

**Practical use.** Show the count distribution, coverage at neighboring junctions and a sensitivity analysis with a common reporting floor. A shared threshold reduces the simplest asymmetry and loses real low-level information. Replacing an unreported count with a presumed one, treating every zero as biological absence or interpreting a 1b → 2 count as uniquely identifying an AR45 protein would all go beyond the data.
