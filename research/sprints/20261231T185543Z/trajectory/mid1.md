# A strong mouse Mid1 signal is difficult to assign to a transcript

**Decision.** Keep the expression observation in the record. Lower its priority as evidence about the MID1 protein. These libraries provide little specific information about a change in full-length coding RNA, and the independent prediction for [human MID1](../glia/second.md) failed. There is no evidence here for a treatment recommendation.

## How an apparently strong signal arose

In two day-seven mouse comparisons in [Hirunagi et al.](https://doi.org/10.1038/s41467-026-70244-2), RNA assigned to Mid1 averaged **0.487×** and **0.634×** the respective scramble controls on the geometric scale with a 0.5 TPM offset. There were three libraries per arm and the control groups [may share animals](pairing.md). Ordering genes by the smaller decrease across the two comparisons puts Mid1 22nd of 15,559. A strong position in that list can be misleading.

- Of the 400 possible separate three-versus-three assignments, six produce a decrease this large in both arms **for Mid1**. At least one gene reaches that threshold in 396 of 400 allocations. Among 501 genes of similar abundance, Mid1 ranks third and 18 allocations have at least one such decrease. A complementary label scheme treating the scramble pairs as units gives 246 of 1,680 for that neighborhood. These calculations describe selection and dependence. They cannot reconstruct a randomization procedure. [Rankings](results/mid_ranks.csv) · [Search across all genes](results/mid_reassign.csv)
- Across the 42 libraries, Mid1 and its pseudoautosomal neighbor Erdr1 give the same ordering in 34 of 42 within-arm pair comparisons. After centering log₂(TPM + 0.5) within arms, their correlation is 0.789 at day seven, 0.157 at week 13, and **0.952** in 21 day-seven libraries outside the two REST-related contrasts. In that last subset each ranks second among 15,854 other labels for the other, behind Mid1-ps1. Correlation can reflect genomic variation, shared measurement, tissue state or regulation. [Arm comparisons](results/par_arm.csv) · [Ranges](results/par_scope.csv) · [Ranks](results/par_rank.csv)
- There is only one case–control pair with **both** Erdr1 values inside the common range per contrast. The unshifted Mid1 ratios there are 0.914 and 1.101. One case has zero Erdr1. Regression across these arms extrapolates and can be sensitive to the offset. Erdr1 is not a validated adjustment variable. [All pairs](results/par_support.csv) · [Adjustment checks](results/par_adjustment.csv)

## What the sequence evidence changes

We examined three archived blocks of 100,000 paired fragments from each of 42 libraries. We first retained matches unique to Mid1 in the original transcript screen. Each match is an exact 31-base word in a read. We then checked those words against all **2,730,871,774 bases** of the GRCm38 primary assembly and separately against a [more complete sequence of this region](https://www.ebi.ac.uk/ena/browser/view/BR001762). The first screen can miss repeated sequences that are absent from annotated transcripts.

| What a retained fragment supports | Expected orientation | Opposite orientation |
|---|---:|---:|
| At least one transcript-specific match | 179 | 149 |
| Both mates support that assignment | 122 | 60 |
| Every matching word also occurs outside X and Y | 13 | 114 |
| Every matching word occurs at least 10 times in the primary assembly | 16 | 105 |
| Every matching word occurs at least 10 times in BR001762.1 alone | 23 | 129 |
| At least one match placed once in the primary assembly, in the X neighborhood | 24 | 2 |
| Strong support with the preceding unique placement criterion | 9 | 0 |
| Both mates meet the same unique placement criterion | 7 | 0 |
| At least one word crossing a supported exon junction | 6 | 0 |

[Aggregate results](results/genome_strand.csv) · [Positions](results/genome_regions.csv) · [Library counts](results/genome_samples.csv) · [Original screen](results/strand_by_region.csv). Rows overlap. Strong means at least one qualifying word on each mate or two nonoverlapping qualifying words on one mate. A junction requires at least eight bases on each side of a discontinuity for every compatible transcript placement of that word. Match orientation is relative to the inferred reverse-stranded library convention. Reverse-stranded libraries normally have read one opposite the transcript. The unexpected direction here therefore means read one in the transcript direction or its mate in the reverse direction.

All 149 unexpected matches fall in the region shared by X and Y. Of these, 141 have at least one match that also occurs off both sex chromosomes. The two fragments with any uniquely placed word are weak. The corresponding loss of expected-orientation fragments is substantial too. Many genuine RNA fragments have multiple genomic matches by construction. A whole fragment can still have an informative combination of short words, and junctions can lack any contiguous genomic match. These are sequence-specificity checks, **not** a new alignment, transcript quantification, or proof of antisense transcription. The counts cannot identify an extra copy as expressed.

[Kasahara et al.](https://doi.org/10.2183/pjab.102.009) describe substantial individual variation in the repeated region even within an inbred mouse strain. That does not establish variation in these particular mice. We have no matched DNA evidence. Public sample labels checked in a separate hippocampal cohort lack the requisite individual DNA measurements. [A possible independent RNA check](cnv-plan.md) remains open. Further sampling from the same mice would not supply biological replication.

## Reproduction

The [read methods](read-methods.md) describe the archive data, dependencies and environment. Use the checked [external files](independent.tsv), [GEO inputs](maturation.tsv), [glia inputs](../glia/sources.tsv) and [additional tables](sources.tsv). The original aggregate tables in this directory supply fixed hashes and metadata. SHA-256 and source details are in [genome_source.csv](results/genome_source.csv). The code also checked the compressed assembly's BSD sum and block count. A separate search via pyahocorasick on the X, Y and BR001762.1 files matched all counts for all 12,735 indexed words. [Independent comparison](results/genome_verify.csv) · [Reference opportunity counts](results/genome_words.csv)

```sh
python3 mid_stats.py GLIA MATURATION OUTPUT
python3 par_coupling.py GLIA MATURATION INPUT OUTPUT
python3 strand_select.py GLIA NCBI CANDIDATES
python3 strand_count.py GLIA NCBI CANDIDATES OUTPUT
python3 genome_map.py GLIA NCBI GENOME OUTPUT
python3 genome_verify.py GLIA NCBI GENOME OUTPUT
python3 genome_fragments.py GLIA NCBI CANDIDATES GENOME OUTPUT
```

The sequence tables contain aggregated results only. In the multiplicity tables, unprefixed flags require at least one word, `all_` requires every qualifying word, `both_` requires both mates, and `strong_` uses the rule above. `old_one` means a single genomic match at X 169,685,199–170,020,000. `old_XY` means exactly one match in that interval and one in the Y pseudoautosomal region. `old_repeat` means at least ten matches. `br_` uses the 700,018-base BR001762.1 sequence alone. [Fragment code](genome_fragments.py) · [Reference scan](genome_map.py) · [Alternate check](genome_verify.py) · [Expression analysis](par_coupling.py) · [Original plan](mid-rest-plan.md) · [Repetitive sequence plan](locus-plan.md)
