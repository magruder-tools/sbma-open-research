# G07–G08 · GangSTR likelihood checks on invented integer evidence

**AI-assisted, preliminary · 18 December 2026 UTC.** [Back to the allele counts](../README.md) · [Earlier probability check](../caller.md) · [Tables](results/)

**What to check before estimating carrier frequency.** With explicit haploid X handling, the same concentrated evidence can pass or miss a 0.05 threshold depending on the number of lengths searched. Even in a diploid example with the winning length unchanged at 38, the operator identified in G06 changes that decision through the denominator of the quality score. Request the exact sex and ploidy arguments, grid bounds, enclosing-support definition, and counts before and after each filter. Check a reference set with independently measured sizes across both sexes and assay types. No frequency correction is warranted from these tests.

These are existence tests of two separate effects on quality score or maximum likelihood (ML). They use the statistical classes of [GangSTR v2.5](https://github.com/gymreklab/GangSTR/tree/e368b9f4dbf7ab7585036a5ff2e68480d0623c80), which identifies itself as 2.5.0. No sequences, alignments, participants, or genotypes from any study enter these tests. The design does not estimate how often either effect occurs.

## Run offline

Use Python 3, a C++11 compiler, GSL, NLopt including its C++ headers, and HTSlib headers. Supply an existing checkout or unpacked source tree for the pinned tag. Use a new output directory.

```sh
python3 G07_replay.py /path/to/GangSTR /path/to/new-results
```

The script checks a combined digest of 36 source and header files, compiles in a temporary directory, and runs the assertions in `G07_verify.py`. The optional `--deps PREFIX` locates non-system headers and libraries in `PREFIX/include` and `PREFIX/lib/x86_64-linux-gnu`. The test build used g++ 14.2, C++11 with -O2, GSL 2.8, NLopt 2.7.1, HTSlib 1.21 headers and Linux x86-64. The unmodified mathops translation unit produced a compiler warning for its unused empty normal_cdf function. No tested path invokes that function.

* `native` uses the tagged statistical implementation. `square` changes only the coefficient on line 63 of [frr_class.cpp](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/frr_class.cpp#L54-L114) from integer exclusive OR with two to integer multiplication by the same standard deviation. It leaves bounds, normalization and every other term intact. This isolates one arithmetic discrepancy with [Mousavi et al.](https://doi.org/10.1093/nar/gkz501), supplementary note §1.1.5, p. 4. It does not validate a replacement model.
* `_exact` additionally substitutes a stable double-precision log-sum-exp for the release approximation, both in allele mixtures and in quality normalization. The suffix indicates a numerical control. Floating-point error remains possible.
* These builds invoke the actual `LikelihoodMaximizer` methods for grid inference, optimization, Q, and, where specified, bootstrap intervals. They begin after read classification. No command-line parser, sequence extraction, aligner, cohort QC, or study executable runs here. The Gaussian PDF and CDF tables are populated with GSL as in [sample_info.cpp](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/sample_info.cpp#L114-L177).
* Unless a row specifies a control, the likelihood settings reproduce the effect of `--targeted --nonuniform` with manual integer insert parameters and default weights. The `--nonuniform` option disables the coverage-dependent count term and off-target use. It leaves the fully repetitive read (FRR) class term and coverage-dependent grid active. The targeted option also changes upstream FRR admission, outside this test. See [option parsing](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/main_gangstr.cpp#L272-L313) and [read extraction](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/read_extractor.cpp#L112-L189).

## Inputs and outputs

Both case files use 75-base reads and three bases per repeat unit. The assumed reference count of 20, Gaussian mean of 200 bp, SD of 50 bp, and coverage values are illustrative. The 200 bp library preparation target in [Pounraja et al.](https://doi.org/10.1038/s41586-026-10345-6), Supplementary Information §S9, does not establish the mean entered into any caller. Their Methods specify 75 bp reads, GangSTR v2.5.0, targeted/nonuniform settings, and supplied insert metrics. The precise deployed binary, per-sample arguments, sex handling, grids and QC implementation are unresolved here.

The final field lists class, integer observation, and multiplicity, in insertion order. E denotes an enclosing repeat count. F denotes an FRR anchor distance in bp. B denotes a flanking lower bound. S denotes a spanning insert length in bp. Coverage is a sample-profile argument. DP is the number of entries added to the evidence pool. An upper override of zero uses the native grid. Nonzero overrides are controls. Bootstrapping uses fresh objects per case with default seed 123 and the release loop of 101 draws for a nominal 100. Confidence bounds can depend on the order of evidence and random stream.

In output TSVs, `a,b` are ML estimates. A zero second slot marks a haploid result. NLL is negative log likelihood. Q is the method's score. Q_resummed re-sums the same ordered grid with ordinary exponential weights and the same numerator multiplier. H is the corresponding one-dimensional mass at the haploid winner, using second slot zero throughout. It has the interpretation below only when the second slot is irrelevant. row_delta and dummy_delta are maximum absolute changes from the first column of the score grid to another column and to the dummy-zero column, respectively. A value of -1 marks omitted intervals or inapplicable diagnostics. The floating-point indicator records invalid operations or division by zero during optimization and Q. Profile tables minimize NLL over the shorter allele for each possible longer length, or use the haploid score directly.

## G07 · Haploid quality

With explicit male coding on X or forced ploidy 1, nonuniform mode, ordinary successful class evaluations, and no count term, each score depends only on the first allele. The code evaluates the second allele but excludes it from the haploid mixture. Zero-support classes can use the finite log sentinel −25. With the default read-probability mode off, the allele-zero logarithm in the optional mode is avoided. The checks confirm that every tested haploid default row is constant across all second-allele entries, including zero. Switching on the coverage term with FRRs breaks this identity.

The [optimization and quality code](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/likelihood_maximizer.cpp#L579-L606) scores the haploid winner (a,0) with a factor of two, while [summing N × N grid entries](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/likelihood_maximizer.cpp#L334-L372). Consequently, in exact arithmetic Q = 2H/N ≤ 2/N. The released approximate sum differs slightly. For instance, when N = 40 and H is effectively one, Q was 0.050068. Do not use the exact bound as a strict floating-point cutoff.

Twelve enclosing observations of 20 give ML 20, CI 20–20, H essentially one, and Q 0.285768 on the native 17–23 grid. Widening only the grid to 17–58 gives 0.047685. The partner case shows how such a range can arise under [shared locus bounds](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/genotyper.cpp#L120-L170). This is an emulation. Batch execution alone does not establish shared gridding. In the analogous native diploid control Q is 0.996252. The release defaults to sex code F. A real run's ploidy requires its arguments or outputs.

With three added FRR observations, changing only the coverage argument from 10 to 20 changes the native range from 17–65 to 17–46 and Q from 0.040876 to 0.066745. The strong short evidence conflicts with the FRRs. The extreme hap_stress case shows that even a haploid ML of 38 and Q above 0.05 can occur with conflicting short enclosing evidence, high assumed coverage, and an upper grid limit of 38.

## G08 · FRR arithmetic and competition

All candidate genotype scores with both alleles ≤50 are unchanged by the isolated coefficient edit. At 50 repeats the PDF difference is zero. Above 50 the edit can affect a competing maximum and the denominator used to calculate Q. With k positive FRRs, coverage C > 0, no off-target observations, and other upper-bound contributions ≤47, the native single-sample upper grid limit reaches 51 exactly when floor(25 + 125k/C) + 3 ≥ 51, subject to ordinary floating-point rounding. Thus C = 50 requires at least ten FRRs in this example.

The diploid mixed example was deliberately designed by optimizing combinations of log-score contributions with the short allele fixed at 20 in a preliminary calculation, rounding to integer evidence, then testing all candidate pairs in the caller. The at38 example was selected by a separate search for a quality threshold crossing. There is no empirical sampling frame.

| Case | Native ML and Q | Square ML and Q | Meaning |
|---|---|---|---|
| mixed | (20,65), 0.05633 | (20,36), 0.07040 | Competing interior maxima. Longer-allele bootstrap intervals are 31–71 and 31–74. |
| narrow | (20,36), 0.13408 | (20,36), 0.13408 | The mixed case capped at 50. |
| at38 | (20,38), 0.04016 | (20,38), 0.06040 | Identical winning NLL of 859.803195. Only the denominator changes the Q comparison. |
| opposite_edge | (20,37), 0.04230 | (20,88), 0.05855 | Example of a reverse shift, at the upper limit on one side. |

The mixed switch survives widening the grid to 100 and replacing approximate log-sum-exp. It vanishes with zero FRRs or class bypass. Perturbing one nonzero cell by one observation in either direction preserves the switch in the 20 non-FRR cases and abolishes it in all eight FRR cases, including when the original grid is held fixed. These are local checks of a constructed case. Perturbations omit bootstrap intervals.

The weak QC arm in the verification script interprets enclosing support as at least one retained enclosing observation, DP ≥10, Q ≥0.05, and each ML estimate inside its interval. In mixed and at38, all enclosing evidence is for the short allele. Literal enclosure of the 114-base tract by a single 75-base read is impossible. The study's exact operational criterion is essential. The calculations cannot establish an actual call change, prevalence bias, direction of error, penetrance, or the relative accuracy of two assays.

## Judgment and chronology

**G07, 5/10 today and 7/10 if confirmed in an actual exposure to these filters.** High confidence for the grid identity under the specified mode, low confidence about how a particular run was configured. In exact arithmetic, each of N values of allele one contributes the same likelihood N times, once for every second value. The numerator doubles the best one-dimensional contribution. This yields the 2H/N relationship. A call with no enclosing observations and a lower search bound of one that reaches at least 38 has N ≥38 and hence Q at most 2/38 in this calculation. That is far below 0.95. Confirm how haploid calls were encoded before attributing any sex difference to this behavior.

**G08, 4/10 today and 7/10 only if orthogonal sizing confirms consequential differences.** With a fixed grid, identical scoring through 50 and consistent tie-breaking, a previously positive maximum crossing from ≥38 to below 38 after the coefficient change must have originally exceeded 50. A new positive crossing by this mechanism must finish above 50. Changes in quality or retention obey neither bound. A long-tail count alone cannot bound the effect of changed selection.

The independent source review started after G06, with grid and quality predictions at 02:20–02:24 UTC. Initial case construction at 02:27–02:30 was deliberately exploratory. Interior peaks followed by 02:32 and the fixed-38 result by 02:38. An independent rerun of the final classes and numerical controls at 02:40 matched the 34 original output files byte-for-byte. The [compact outputs](results/) omit detailed likelihood profiles and some perturbation controls regenerated by the script. The upstream compiler warned about a missing return from an unused normal_cdf function. The tested paths did not call it. A [source marker check](version_evidence.tsv) covers 17 version tags and a later revision. It does not verify deployed binaries. A focused check of the issue tracker and literature found discussion of haploid support, but did not establish whether these exact issues were previously recognized. No priority claim.
