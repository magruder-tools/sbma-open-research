# A repeat-length probability differs from the published model

**G05–G06 · AI-assisted, preliminary · 18 December 2026 UTC.** This is a statistical software audit with abstract parameters. No individual read or participant genotype was examined. [Back to the biobank checks](README.md).

## G05 · What enters the score?

**02:16 [prediction](caller-forecast.md), 02:17–02:18 source inspection.** The [Pounraja paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13190288/), Methods on exome calling, specifies GangSTR 2.5.0 with targeted and nonuniform modes and insert metrics. [Supplement §S9](https://pmc-oa-opendata.s3.amazonaws.com/PMC13190288.1/41586_2026_10345_MOESM1_ESM.pdf#page=14) describes a 200-base mean shearing target and 75-base paired reads. Section S2 attributes a gap around 24–25 triplets to about 75 bases, calling that the average insert size. The read length, fragment target and realized insert-size distribution are distinct. The actual means and standard deviations supplied by sample are unknown.

* An AR allele with 38 consecutive triplets already spans 114 bases. One 75-base read cannot enclose it. A shorter partner can supply enclosing evidence. The Methods give two alternative routes to the high-quality set. The first uses Q ≥0.95 alone. The second also requires enclosure, depth ≥10, Q ≥0.05 and a maximum-likelihood estimate inside the interval. A count of enclosing reads at a diploid locus does not establish direct support for the longer allele.
* The [v2.5 defaults](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/options.cpp#L44-L46) include default sex F. In [the local ploidy rule](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/likelihood_maximizer.cpp#L150-L159), an explicit ploidy overrides sex. Otherwise a male X is called haploid if male sex is supplied. The [manual](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/README.md#calling-on-sex-chromosomes) notes the need to specify sex. The paper alone does not tell us the actual setting.
* The two-read-length transition forecast is present for both [fully repetitive reads](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/frr_class.cpp#L99-L104) and [spanning pairs](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/spanning_class.cpp#L58-L97). This is a change of formula at 50 triplets for 75-base reads. The two sides meet at the boundary. No forbidden range of allele sizes follows.
* The [option parser](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/main_gangstr.cpp#L272-L294) sets genome-wide mode off and disables coverage and off-target terms. The [likelihood](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/likelihood_maximizer.cpp#L391-L469) still includes the individual fully repetitive read (FRR) contributions. The [class probability enters each contribution](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/read_class.cpp#L99-L150) unless the separate read-probability-only mode is selected. The [defaults](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/options.cpp#L65-L95) give FRRs weight 1. With no FRRs the operator discrepancy examined below has no direct effect.

**Judgment.** Current impact 4/10. High confidence in versioned code behavior under stated options, low confidence concerning extra options and actual evidence in any sample. Report ploidy used, cohort grid, quality score, counts by read class and whether any enclosing read supports the longer allele.

## G06 · An integer operation changes the weight of very long alleles

**02:18 [prediction](integral-forecast.md) after spotting the operator, 02:19 model check, 02:22 quantitative replay.** The [Mousavi et al. model](https://doi.org/10.1093/nar/gkz501) uses a mixture of read classes. On [Supplementary Note pp. 2–4, §1.1.5](https://pmc-oa-opendata.s3.amazonaws.com/PMC6735967.1/gkz501_supplemental_file.pdf#page=4), the coefficient of a difference of Gaussian densities is minus the **variance**. The [v2.5 source, line 63](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/frr_class.cpp#L54-L104) applies bitwise exclusive OR with 2 to an [integer standard deviation](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/read_class.h#L83-L86), then converts to floating point. At SD 40 the magnitude is 42 where the printed formula gives 1,600. The spanning class uses multiplication.

### Why the effect has a location and can reverse

Let r be read length, L the repeat tract length in bases, b = 2F + L for flank length F, and f and G the normal fragment density and cumulative distribution. For L ≥ 2r, hold the implementation’s normalization fixed. Before normalization, integrating the class width gives

    integral from 2r to L of (x−r)f(x) dx + (L−r)[G(b)−G(L)]
      = (μ−r)[G(L)−G(2r)] − σ²[f(L)−f(2r)] + (L−r)[G(b)−G(L)].

The common divisor is `[G(b)−G(2r)] × (b−2r)`. The coefficient follows directly from f′(x) = −(x−μ)f(x)/σ². For ordinary integer SDs above two, the implementation exceeds the formula wherever f(L) > f(2r). With μ = 200 and r = 75 this holds at 150 < L < 250, then reverses. The operator has **zero direct effect through 50 triplets**, including 38. It can still change which candidate wins when an estimate above 50 competes with one below it.

### Sizes of the differences

At read length 75, nominal fragment mean 200, illustrative SD 40 and default flank length 3,000, the ratio of the class probability as coded to the printed version is

| Triplets | 38 | 50 | 51 | 55 | 60 | 65 | 84 | 100 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Ratio | 1 | 1 | 1.010 | 1.044 | 1.072 | 1.083 | 0.996 | 0.946 |

The forecast of a >5% excess somewhere in 55–70 was met. It holds in all six SD settings (20–80) at mean 200, but only **16/48** mean-by-SD settings at read length 75 overall. At mean 150 the ratio is below one throughout that band. These scenarios are deliberately varied, not a sample from the study's libraries. [Main curve](results/primary_curve.csv) · [All scenarios](results/insert_sensitivity.csv). The ratio is for one term, not the ratio of carrier counts, genotype probabilities or risk. Other read classes, evidence depth, quality filters and the genotype search all matter.

### A separate lower-bound ambiguity at 38

Post hoc. Supplementary equation (2) describes support starting at r. Equation (8) integrates from 2r. For r < L < 2r the printed equation (9) and the code both use G(b)−G(L). But if one consistently enforces the 2r integration limit and the code’s normalization, the width is L−r across that interval and the mass is G(b)−G(2r). At 38 triplets the printed expression is then 1.10049 times the consistent-2r calculation in the illustrative example. Which fragment support should apply depends in part on how overlapping pairs are processed. This is a second modeling sensitivity. It cannot be attributed to XOR or used to correct reported sizes.

**Judgment.** Current impact 5/10 for statistical quality checks, high confidence in the arithmetic discrepancy and low confidence in its contribution to the observed histogram. Potential 7/10 only if the comparison changes classifications against independent sizing in real data. A later independent audit reproduced the analytic direction and the version-specific option logic. The top revision inspected, [6ea9b2b](https://github.com/gymreklab/GangSTR/tree/6ea9b2b8daca51dcab1f0e46210622b94b52ff17), had the same FRR source. No claim of first discovery.

**Discriminating test.** On an authorized reference set, compare the exact processing version with only the coefficient changed, then vary support separately. Include both sexes, true length on either side of 38 and 50, long WES-only calls, calls with no repetitive reads, and independent sizing. Report shifts in maximizing length, confidence, filter status and agreement at 38 for each group. A flat result would leave the formula correction relevant to software but demote it for SBMA frequency work.

## Reproduction

Use Python 3.12 with SciPy. From this directory run

    python frr_check.py /tmp/sbma-class

The [script](frr_check.py) independently evaluates both expressions and checks numerical integration at 1,374 parameter settings, including short, boundary and long lengths. Maximum absolute difference from the consistent-support calculation was 2.1 × 10⁻¹⁷. Read lengths 100 and 150 provide additional controls. The code uses the supplied-metric Gaussian model, as in [sample_info.cpp](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/src/sample_info.cpp#L115-L169). Empirical insert histograms need separate treatment.

For a direct optional check on a machine with g++, obtain the [v2.5 source](https://github.com/gymreklab/GangSTR/tree/e368b9f4dbf7ab7585036a5ff2e68480d0623c80) separately. Run

    python frr_check.py /tmp/sbma-class --source /path/to/GangSTR

This verifies the pinned source and header hashes and compiles just the original class-probability function in a temporary harness using normal CDF and density lookups. It agrees with the independent calculation to 2.1 × 10⁻¹⁷ across 8,952 settings. The check isolates the method. It does not run the analysis pipeline or include sequence, read or participant data.
