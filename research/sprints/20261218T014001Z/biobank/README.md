# Do the expansion counts mean the same thing across assays?

**AI-assisted, preliminary · 18 December 2026 UTC.** Original checks on [Pounraja et al.](https://doi.org/10.1038/s41586-026-10345-6) and the published calling model. All frequency comparisons below concern reported repeat calls. No clinical diagnoses, penetrance or corrected prevalence are inferred. A discrepancy in software can be real even if no one changes classification.

**Most useful action.** For AR, report separate counts of missing, single-threshold and double-threshold calls by sex and by ploidy used at analysis, on the *same* UK Biobank people after both filters. For a subset with independent sizing, separate calls near 38 from the much longer calls. Report which evidence and quality rule carried each length class. This can distinguish at least three explanations that a high correlation of repeat lengths cannot.

[Two distribution checks](#g02--zero-double-calls-has-a-different-meaning-in-the-two-sources) · [Length peaks](#g03--a-second-exome-peak-recurs-in-one-evaluable-comparison) · [Statistical caller audit](caller.md) · [Input and rerun instructions](#sources-and-replay)

## G01 · A tempting paired lower bound fails

**01:42 forecast, 01:47 retraction.** The prior [GE-01 and GE-02](../../../genetic-evidence/) already compare the frequencies by ancestry and challenge a two-repeat offset. [Table S12](results/ukb.csv) gives 5,836 qualifying UKB exome calls at ≥38 on the four sheets. S11 B5:D5 gives 452,693 exomes, 465,021 genomes and 448,109 called both ways. Removing all 4,584 unpaired exomes and all 290 S1 genome positives from the 5,836 appears to force at least 962 discordances.

**Do not use this lower bound.** S1 H4 after quality control reports only 451,576 genomes. The 13,445 extra losses could absorb the proposed bound. The sex and category mismatches below matter too. The Spearman 0.786 in S11 and the one-repeat median offset cannot recover the missing joint table. Impact 4/10 for biobank analysis. High confidence in the denominator warning.

## G02 · Zero double calls has a different meaning in the two sources

**01:49 prediction after inspecting the counts, 01:52 result, 02:15–02:16 lower cutoff and comparator checks.** S1 calls its categories “heterozygous” and S2 uses “homozygous” for both sexes, including males at AR. A male with one ordinary X has just one allele here. These words leave open whether the categories refer to thresholds, identical repeat counts, or computational allele representations.

**A conditional falsification test.** Suppose each person contributes at most once to S1. Suppose the S2 male summary includes every positive male in S1, women positive twice in S2 have two alleles crossing the threshold, and tables use the same post-filter people apart from explicit differences. To minimize the implied number of qualifying female alleles H, assign all S2 male positives and any unexplained records to S1 positives, including women with two in S1 once. To maximize H, allow S1 to exclude both S2 categories. Use the cutoffs as cumulative for the 36 sensitivity check.

| AR source and cutoff | S1 count | S2 men | S2 women with two | Implied female alleles H | Expected women with two if randomly paired |
|---|---:|---:|---:|---:|---:|
| Exome ≥38 | 13,293 | 3,670 | 0 | 9,581–13,293 | 41.01–78.94 |
| Genome ≥38 | 290 | 79 | 0 | 211–290 | 0.044–0.083 |
| Exome ≥36 | 23,864 | 7,239 | 0 | 16,583–23,864 | 122.85–254.42 |
| Genome ≥36 | 738 | 216 | 4 | 526–746 | 0.274–0.551 |

On exomes S2 F4 + F6 = 559,579 + 386,935, or 42 shy of S1 G4. For the main test H is therefore at least 13,293 − 3,670 − 42 = 9,581. Among N = 559,579 women, distribute H marked alleles uniformly without replacement among 2N slots paired within people. Expected doublets equal H(H−1)/(4N−2). The chance of none is 2ᴴ × choose(N,H)/choose(2N,H), or the product over i = 0,…,H−1 of (2N−2i)/(2N−i). At 9,581 this is 1.09 × 10⁻¹⁸. At most 2,586 marked slots would allow a probability of zero ≥0.05. On genomes the corresponding chance of none at ≥38 is 92–96%.

In a sensitivity check assign z qualifying paternal and H−z qualifying maternal X chromosomes uniformly and independently within each parental set. The no-overlap probability is choose(N−z,H−z)/choose(N,H−z). At H = 9,581 the smaller origin group must have at most 176 to reach 0.05. These figures describe a model stress test. They are not disease association P values. Selection of fathers, unequal parental frequencies, correlated ancestry, calling quality and sample filters all matter.

**Two challenges to a biological explanation.** At the lower genome cutoff S2 G5 already lists four doubles, *more* than simple pairing predicts. The conditional probability of four or more is 0.00018–0.00243. In a different autosomal comparison, FXN at 66, S1 H24/N24 and S2 rows 10–11 give 28 doubles versus 22.86–23.05 expected under analogous counting conventions. The latter is a context check only. Neither is a matched control for AR. The 36 and FXN checks follow the 38 finding. The thresholds overlap and these are exploratory diagnostics.

**Where the test can break.** A male called diploid with discordant estimated lengths could appear in S1 but not S2. “Homozygous” could mean *identically sized* alleles, a stronger condition than two alleles each ≥38. Double expansions might be undercalled, collapsed or excluded. Input cohorts, cutoffs and table-generation versions might differ. Each can defeat the calculation before considering any reproductive mechanism. Therefore the strongest result is a precise cross-tabulation request. [All inputs and ranges](results/pairing.csv). Impact 4/10 today, potential 6/10 if recoding materially alters estimated frequencies. High confidence in the conditional arithmetic, low in applying the labels literally.

## G03 · A second exome peak recurs in one evaluable comparison

**01:54 [forecast](../g03-forecast.md), 01:59–02:00 result, 02:17 reconciliation.** In Supplementary Figure 1 a second set of AR exome labels appears after an almost empty stretch. The [published peer review](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM4_ESM.pdf) pp. 18–19, reply lines 185–194, notes the 24–25 gap and possible AR coordinate shifts. A shift of a repeat or two by itself does little to explain a second peak this far out.

| Printed labels summed by length | 47–54 | 55–62 | 63–70 | 55–100 |
|---|---:|---:|---:|---:|
| AR exome | 5 | 284 | 229 | 721 |
| AR genome | 3 | — | — | — |
| DMPK exome | 22 | 249 | 143 | 554 |
| DMPK genome | 162 | 80 | 61 | 206 |

A dash indicates no printed label. Blanks add nothing to label sums. Zeros are not established from the source tables. The captions say “both alleles” and refer to the whole source cohorts. Labels are neither a patient count nor necessarily post-QC. DMPK, Supplementary Figure 10, meets the forecast. **The forecast of at least two demonstrable comparators was not met.** Seven of eight comparison plots group everything over 50 in one bin. ATXN2 and HTT list 17 and 25 exome observations in that bin. ATN1, ATXN3, ATXN7, CACNA1A and JPH3 have no visible exome label there. Only DMPK had adequate resolution. [All comparisons](results/tail_sums.csv).

**A failed reconciliation limits interpretation.** In DMPK the exome labels from 49 upward sum to just 563, even assigning the entire 49–50 bin to the upper category. S1 M13 lists 599 people at ≥50. Both cannot be exhaustive under the same size definition and sample. Verify bar boundaries, overflow, labels, filtering and versions before using the totals. The paper’s supplement §S6 reports eight of 30 selected DMPK exome positives also crossed the genome threshold. Visual read-depth review suggested expansion in more, without exact sizing. AR was not in that comparison. The small second mode does not explain the much more common AR calls near the threshold.

**A calibration check.** In Figure 6 WES, the CACNA1A 19+ and 20+ label sums are 625 and 319, matching S1 K9/M9. WGS gives 111 and 87, matching L9/N9. S1 K18 + M18 for ATXN1, a failed-QC locus, exceeds its exome sample count. These support interpreting at least some lower cutoffs as cumulative. They cannot settle how X calls were handled.

Impact 4/10 for choosing validation samples. High confidence in the visible shape, low confidence in causal attribution. True expansions, selection and plotting differences remain credible. Matched independent sizing should deliberately include each side of the apparent gap.

## G04 · The genome denominator loss may be almost entirely male

**02:00 observation, 02:16 verification.** Assume S2 genome rows are stable sex-specific subsets of a single 465,021-person source, as suggested by the cohort description. PABPN1 alone supplies 252,112 women and 212,908 men (F12:F13), leaving room for just one more person. AR has 252,103 and 199,473. It follows that of the 13,445 people absent from the AR count, **at least 13,435 are men** and at least nine are women. If all are classified in the two categories, the male losses are 13,435 or 13,436. The implied loss rate is about 6.3% in men and at most 0.004% in women. It is unsafe to infer the same loss rate at the expansion cutoff.

S1 agrees with the S2 totals for six of seven genome loci checked. RFC1 is an exception by 2,733. The X loci ARX and SOX3 also show different sex-specific losses, without the same AR imbalance. S3 ancestry rows cover 942,607 exomes and 13,249 reported AR positives, while S4 covers 450,359 genomes and 290 positives. These are further reasons to specify the universe in each table. [All loci](results/genome_qc.csv). Impact 5/10 for male frequency analysis. High confidence conditional on common-pool membership. Sex-specific QC, ploidy rules, sample versions or eligibility could differ. Obtain failure counts by reason, sex and repeat-length evidence.

## Sources and replay

I inspected the [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190288/), [supplementary PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM1_ESM.pdf), [workbook ZIP](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM3_ESM.zip) and the review linked above. For the manual plots see PDF pages 17–22, 24 and 26–27. In [tails.py](tails.py) the transcribed bins start at 47–48 and continue by two, then >100. Verify label sums against those images. Supplementary Table 7 AR 0.01% cutoffs of 89 and 76 in GHS and Mayo versus 42 in UKB are further context, not independent samples of the UKB exome–genome comparison. Inputs are aggregate and the paper and images are not redistributed.

With Python 3.12 and openpyxl 3.1.5 download the linked ZIP unmodified. From this folder run

    python pairing.py /path/to/41586_2026_10345_MOESM3_ESM.zip /tmp/sbma-tables
    python tails.py /tmp/sbma-tables

The [pairing script](pairing.py) verifies the archive hash, tests the exact probabilities against enumeration in small examples, and produces tables for comparison with [results](results/). For numerical checks on the caller see the [separate technical analysis](caller.md).
