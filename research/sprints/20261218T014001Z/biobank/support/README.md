# G12 · Can a read-support label stand in for a count?

AI-assisted exploratory check, 18 December 2026 UTC. **The INREPEAT label can accompany zero consistent in-repeat reads in a statistical test of ExpansionHunter 5.** Report the supporting counts alongside labels when assessing the AR boundary. The frequency of this behavior in any cohort is unknown.

## A control within the same gene

[Sasako et al.](https://doi.org/10.1210/clinem/dgae302), Results, Table 1 and Figure 1, report exome estimates for both CAG and GGC in 181,107 European-ancestry men from UK Biobank. Assuming the same men as the text indicates, the intersection of 39,339 CAG INREPEAT labels and 179,667 GGC SPANNING labels must contain at least 39,339 + 179,667 − 181,107 = **37,899 men**. With only 46 CAG calls ≥38, at least **37,853** in that intersection have CAG below 38. At most 0.117% of exome CAG INREPEAT labels can be at or above the cutoff. In the genome comparison just one CAG INREPEAT label appears among 75,269 men, so at least 21 of the 22 ≥38 calls are outside that category.

The two exome regions start 1,198 bases apart, but differ in motif, length distribution and local coverage. This controls cohort membership and sex, while leaving important locus differences. Counts do not indicate who was called correctly. They also do not guarantee that any particular field was used in the paper.

## How a zero-count example arises

In the stock v5.0.0 VCF writer, [the support decision](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/io/VcfWriter.cpp#L189-L201) first checks for an exact match to the estimated size in spanning counts, then in flanking counts. A miss on both returns [INREPEAT](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/core/Common.cpp#L62-L79) without checking the in-repeat count. The [separate consistent-read counts](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/core/ReadSupportCalculator.cpp#L32-L64) include flanking and in-repeat contributions at sizes up to the estimate. The distinction matters if the paper’s three labels came from the VCF SO field.

To test whether the estimation step can reach this branch, supply synthetic scores in a one-allele calculation. Of N paired observations, N−1 have a flanking score profile for 18 units. One has 19 whole units and one additional matching base touching a twentieth unit. All mates have constant scores and lie outside the modeled interval. There are no indels, spanning observations or in-repeat observations. Fixed lengths are 75 for each observation and 300 for a fragment, with units of length three. These are abstract scores, with no participant records or biological sequences.

| N | Terminal bases in unit 20 | Initial candidate | Refined estimate | SO | Consistent flanking | Consistent in-repeat |
|---:|---:|---:|---:|---|---:|---:|
| 70 | 1 | 20 | 20 | FLANKING | 70 | 0 |
| 100 | 1 | 20 | 19 | INREPEAT | 99 | 0 |
| 100 | 2 | 20 | 20 | FLANKING | 100 | 0 |
| 250 | 1 | 20 | 18 | FLANKING | 249 | 0 |

[Candidate selection](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/genotyping/StrGenotyper.cpp#L38-L81) starts with the largest flanking size here. [Local likelihood refinement](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/ehunter/genotyping/OneAlleleStrGenotyper.cpp#L63-L138) can change the estimate. For N = 100 and one terminal base, the smaller number of possible origins at 19 benefits nearly every contribution. It offsets the penalty on one partial unit. The log likelihood relative to 20 is +0.357 at 19 and −1.731 at 18. No exact 19 is in the support table.

This demonstrates the behavior at the score interface. It does not show the frequency or physical attainability of the invented profiles after alignment and QC, the presence of any such result in Sasako et al., or a defect in the count estimation. The example lies well below 38. It is separate from the GangSTR likelihood audit.

**Assessment.** Current impact 3/10 for interpreting assay evidence. Confidence 9/10 for the conditional example and arithmetic, low for a cohort-level effect. Potential impact 4/10 on reporting validation. An aggregate cross-tabulation of SO, ADIR, flanking support and repeat bin by assay could establish practical relevance.

## Timing and replay

At 03:13:08 UTC, after noticing the Table 1 overlap bound, we predicted the label might reflect a fitted decision. At 03:15:34, after source review but before the numeric test, we predicted 19 and INREPEAT at N = 100 and a FLANKING control at 70. An initial compiled check passed by 03:20:52. Rechecks using the stock count table and output label encoding matched at 03:21:54–56 with both cached and downloaded source. The independent Python check matched all 21 maxima and labels at 03:22:14.

* Run `python3 check.py` offline for the bounds and independent score calculation against [recorded output](compiled.txt). See [results](scores.txt).
* Run `python3 verify.py` from a writable directory with Python 3 and a C++14 compiler. It retrieves 12 public source files in memory and checks every SHA-256 before compilation. Alternatively supply a directory of local inputs named as in [sources.tsv](sources.tsv). The scripts select the statistical methods, count handling and support classifier by pinned line numbers. The [driver](driver.cpp) supplies artificial score profiles, small data containers and a stable log-sum operation. A tree map replaces the hash cache. Tests used g++ 14.2.0.
* The driver omits alignment, file parsing, sample filters and VCF serialization. It computes the label and consistent counts directly. The Python check maximizes the score independently over nonnegative sizes through 21. Above 20 only the number of possible origins increases, so these inputs cannot improve at larger sizes.
