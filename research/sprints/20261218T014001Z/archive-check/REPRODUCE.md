# Reproduction guide for GSE193539

This package contains aggregate checks, source locations and code. No raw sequence records or per-read links to sequence content are included.

## Quick verification

Use Python 3.12, NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0 and openpyxl 3.1.5. Run in this directory. The aggregate verification is offline.

```sh
python src/verify.py results
```

The matrix and workbook analysis needs only two downloadable GEO tables and one article supplement, totaling about 6 MB. It tests all 27,720 partitions and calculates the nine list discrepancies.

```sh
python src/run.py --matrix-only --inputs inputs --out recomputed
```

For full reproduction, use a 64-bit Linux environment with a C++17 compiler named `g++` and zlib headers and library. The program compiles the supplied C++ source files inside the selected local input directory. The archive endpoint must support HTTPS ranges. Reserve at least 1.5 GB local storage and roughly 2 GB free memory. A run may take tens of minutes with remote traffic. It reads under 1 GB of public files, including small FASTQ prefixes.

```sh
python src/run.py --inputs inputs --out recomputed
```

When an archive request is interrupted, rerun with the same input directory to resume cached files. Use a clean directory if upstream sources or code have changed. Temporary counts are local intermediate products. Validate hashes and investigate any unexpected change to public content. ENA file packaging and metadata can change. The ranges are inclusive byte positions in the compressed files as obtained for this analysis.

## What each check does

* [Source files](results/inputs.tsv), [registry checks](results/record_inputs.tsv), [technical control records](results/control_inputs.tsv), [control quantifications](results/control_matrix_inputs.tsv) and [marker references](results/marker_reference_inputs.tsv) identify primary URLs and SHA-256 hashes. The tabular comments and corrections search is a point-in-time check.
* [Crosswalk](src/crosswalk.py) recovers normalized counts as 2 raised to the GEO normalized value, less one. It checks that this is consistent with one size factor per column. On each of three published lists it selects genes with normalized count ≥10 in all twelve columns and partitions by parity of Ensembl numeric ID. The training loss is the equal-contrast mean of mean absolute errors between observed group log₂ ratios and published log₂ fold changes. The test genes had no role in that optimization, but come from the same paper and selection process. The all-gene check uses a small positive constant to preserve the direction at zero. Interpret those all-gene magnitudes cautiously.
* [Archive](src/archive.py) reads 8 MiB of compressed R1 sequence per sample and records hashes. [Fingerprint](src/fingerprint.py) and [C++ counter](src/read_fingerprint.cpp) compare exact 31-base windows at zero-based offsets 20, 60 and 100 with all GENCODE M25 transcript sequences. Ambiguous windows are ignored. At least one unique hit and no incompatible unique hit are required to assign a read to one gene. [Matching](src/paired_identity.py) centers each gene across the twelve profiles within an assay and computes the Pearson correlation across genes for every candidate pair. It also repeats centering within the proposed three study groups. A one-to-one assignment maximizes summed correlations. The individually best matches agree.
* [Reporter checks](src/reporter_check.cpp) and [reference checks](src/marker_specificity.py) use canonical human AR and a generic GFP-family marker for identity diagnostics. The mouse Ar comparator uses full GENCODE Ar transcript windows after removing matches to the human coding reference. Coverage and transcript lengths differ. Absolute rates across species are not expression ratios. The two regional counts require two disjoint matches within the first 1,500 or remaining coding bases respectively. The reporter protein screen searches both orientations and all frames. No repeat lengths are inferred.
* [Additional archive ranges](results/replication_ranges.tsv) specify the first 40 MiB per primary run and first 8 MiB per same-model control run. [Additional analysis](src/replication.py) skips the complete reads already counted in the first 8 MiB of each primary run. It includes the next complete records through 40 MiB. Reads spanning the boundary enter only once. [Matched-length check](src/comparison_fingerprint.py) uses the first 101 nucleotides in the first 8 MiB of each of the 27 libraries, with 31-base windows at offsets 4, 35 and 66. This is a sensitivity using earlier reads. [Control contrasts](src/control_matrix.py) sum deposited Salmon NumReads by GENCODE M25 transcript-to-gene ID and compare gene CPM directions to the source table, also checking TPM. The original use of Ensembl 102 and tximport may differ.
* [Workbook audit](src/book_audit.py) uses Ensembl IDs throughout. Sign and significance membership come directly from the three published hit tables. Untreated WT, saline and treated means are calculated from the normalized GEO matrix. The alternate WT ratios illustrate sensitivity. If a gene has untreated mean U, treated-to-untreated ratio F, treated-to-control group-size ratio r and pooled mean B, then U = B(1+r)/(1+rF). For genes A and B the ratio of untreated means is the ratio of their pooled means multiplied by (1+rF_B)/(1+rF_A). Its endpoints as r ranges over nonnegative values follow by taking r to zero or infinity. This is an arithmetic illustration under the model and is separate from the original fitted analysis.


## Transcript-boundary checks

[The archive boundary script](src/junctions.py) screens the same cached R1 records using the public human AR coding sequence and transcript. It checks flanks adjacent to the annotated glutamine repeat and identifies recurring AR coding-end neighbors. The primary repeat analysis allows at most one difference in a 24-base flank beside at least eight uninterrupted glutamine codons. Quality refers to the reported base-quality values. Phred 30 for an individual differing base and Phred 20 throughout an observed tract are distinct criteria. Sample and start-offset counts describe recurrence. They cannot distinguish every possible PCR duplicate.

[The sensitivity analysis](src/anchor_sensitivity.py) checks 20 and 28 bases as well. Only anonymized class labels and aggregate results are retained. L0 and R0 denote the public human reference. Other labels index recurring differences separately at each width. In [the 24-base results](results/repeat_flank_classes.tsv), L1 and R1 denote the respective recurring alternate flanks. The term R1 here is an internal class code and has no connection with the first read in a sequencing pair. A read spanning both boundaries can count as two boundary observations, so [distinct RNA read records](results/repeat_unique.tsv) are also tabulated. Every reported tract length measures what was visible in an individual fragment. A maximum is not an allele-size estimate.

The coding-end test checks identity of the immediately adjacent sequence against [the cDNA reference](results/boundary_reference.tsv). A sensitivity test moves the anchor one codon inward. Coding-end results are limited to neighbor classes seen in at least two libraries. The repeat and coding-end analyses share the same source RNA as the archive marker checks, including some of the same fragments.
