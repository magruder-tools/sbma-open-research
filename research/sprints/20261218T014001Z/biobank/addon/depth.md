# G10 · What can “low depth” mean here?

The initial shortcut treated 10× as a threshold on an individual site count. At illustrative Poisson means of 15 and 30 that gives 14,872 and 1.8 expected losses in the G04 reference sets. **Withdraw that as an explanation.** The public caller estimates depth over flanking regions. Its “LowDepth” label can also flag too few reads crossing a boundary.

## Public reference paths

* Standalone ExpansionHunter v4.0.2 [defaults](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/common/Parameters.hh#L145-L157) to minimum depth 10 and five reads crossing each boundary. [RepeatAnalyzer](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/region_analysis/RepeatAnalyzer.cpp#L68-L84) reduces five to two by integer division for one allele. [Breakpoint support](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/filtering/GraphVariantAlignmentStats.cpp#L89-L135) requires [at least ten bases](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/filtering/GraphVariantAlignmentStats.hh#L74) on either side. An insufficient locus depth can prevent a call. Insufficient breakpoint support can mark a call as low depth even when estimated depth passed.
* [LocusStats](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/stats/LocusStats.cpp#L58-L112) uses the mean length R and number K of eligible reads starting in either flank. The estimate is RK/(L + U − R), where L and U are flank lengths. [Input pair selection](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/region_analysis/LocusAnalyzer.cpp#L127-L153) matters. The [genome-wide override](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/region_spec/LocusSpecification.cpp#L87-L98) targets another variant subtype.
* [Default extension length](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/input/ParameterLoading.cpp#L81) and [flank construction](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/input/LocusSpecDecoding.cpp#L258-L267) give L = U = 1,000 here. At R = 150 the minimum K is 124. These open-source defaults are a reference. UK Biobank’s exact DRAGEN configuration is unverified.

## Two explicit sensitivity models

G04 uses 212,908 male and 252,112 female PABPN1 calls as reference counts, with one additional person of unspecified sex in the full set. Conditional on stable group membership, AR losses are at least 13,435 and 9. These are counts missing after filtering, with no observed reason for each loss.

1. If eligible starts are independent Poisson counts with mean d × 1,850/150, d = 15 yields 0.17 expected male losses at the depth gate. This ignores pairing.
2. Allow dependence between the two ends of each fragment. For an idealized 2,069-base region including the 69-base reference repeat, count only fully contained fragments of fixed length F. Assume they align completely, without errors, with two 150-base ends. Independent numbers of fragments start at each possible position, Poisson with mean d/300. Here d is nominal depth before boundary exclusions. Other origins are omitted. Boundary clipping, unequal coverage, capture and local alignment failure could change the counts.

For F = 350 there are 1,720 possible fragment starts. Of these, 138 contribute one eligible end and 1,582 contribute two. K = X + 2Y with independent Poisson means 138d/300 and 1,582d/300. Sum P(Y = y) P(X ≤ 123 − 2y) for y = 0,…,61. Each breakpoint is crossed sufficiently at 262 start positions. An upper bound for expected additional losses sums the two marginal lower-tail probabilities at their respective threshold, multiplied by group size. This does not require independent endpoints or filters.

| Male nominal depth | Fragment length | Expected depth failures | Upper bound on additional breakpoint failures |
|---:|---:|---:|---:|
| 12 | 350 | 64,310 | 137.33 |
| 15 | 300 | 817 | 12.28 |
| 15 | 350 | 1,728 | 12.28 |
| 15 | 500 | 12,078 | 12.28 |
| 18 | 350 | 5.28 | 1.061 |

At d = 30 and F = 350, expected female losses from the two mechanisms together are below 0.05. These are conditional expectations under declared assumptions, not limits on observed data. The code also reports intermediate fragment sizes and female sensitivity. No fitted depth, fragment length or additional mixture can be inferred from the published loss totals. An informative aggregate check would separate no calls, coverage below threshold, insufficient boundary support and other losses by sex and locus.
