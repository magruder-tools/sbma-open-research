# Does the UCL statistical pattern fit ordinary age adjustment?

AI-assisted preliminary analysis of aggregate statistics, 18 December 2026 UTC. All human observations come from one paper. No participant-level data, individual ages or reconstructed case records are used.

**Decision.** When interpreting the UCL correlations, request the variable and units used for adjustment, whether age advances at return visits, the visit selection rule, counts by analysis and the definition of the follow-up interval summary. The numerical evidence for [a shared additional adjustment within each block](../partial/README.md) is much stronger than the evidence for any particular identity of that variable.

**Principal result.** Taking whole baseline years as the extra predictor fails a necessary check on the lab–functional-item correlations, even allowing rounding to a year. Monthly age and other fractional-year measures still have multiple candidates. In a separate case–control analysis, a model that holds age fixed at its baseline value has a surprisingly tight conflict with the reported ages if age is stored in months. The latter conclusion depends on assumptions about sample inclusion and rounding.

The case–control and within-case analyses are **different tests**. No result here licenses carrying a formula, sample count or visit assumption from one to the other. The tighter joint result in P41 requires an explicit overlap scenario. A statistic that clears a necessary bound need not be feasible in an actual dataset.

## P39 · Does the case–control model carry baseline age forward?

**Forecast 03:30:08, first result 03:31:21, exact rounding check 03:37:36.** Start with the three-column model in [P32](../ucl_design/README.md) on 119 UCL proteins, assuming its smallest candidate determinant, one integer covariate and four-decimal outcomes. Its conditional counts are 11 control and 48 case records. None of those 119 is in the selected 40. Interpreting the integer covariate as age in months would require

    combined within-group centered sum of squares W
      = 452,841,853 / (11 × 48 × 12²) = 5,955.937671 years²
    absolute difference of means G
      = 15,703 / (11 × 48 × 12) = 2.478378 years.

Table 1 gives 12 controls, age 59.4 years (SD 10.7), and 19 cases, age 60.8 (SD 9.3), of whom 17 have one or two follow-ups. Assume these are summaries of baseline ages, with means and sample SDs rounded to one decimal place. Use upper variance sums V₁₂ = 11 × 10.75² and V₁₉ = 18 × 9.35². Suppose no control occurs more than once and no case more than three times in the regression. Hypothesize for now that each return uses the same age as at baseline.

### First test using exactly the same ages for Table 1 and the regression

Imagine all 19 baseline ages repeated three times. Keeping n observations out of N with mean shift x costs at least nN x²/(N−n) of centered sum of squares, by decomposing variation within and between retained and omitted groups. For the 11 of 12 control and 48 of 57 case records the multipliers are 132 and 304. The absolute fitted gap requires shifts totaling at least δ = G − 1.5 years. Minimizing the loss over both shifts gives

    W ≤ V₁₂ + 3 V₁₉ − δ² / (1/132 + 1/304) = 5,903.902895 years².

The gap requirement eliminates a frozen-age explanation that the simpler variance bound of 5,992.0025 in P34 had left open.

### What if age was rounded to months before analysis?

The Table 1 baseline age and the integer month age in the regression could differ slightly. A common additive offset cancels. Allow errors in [−ε, ε] after that offset. Both nearest and completed month ages fit this convention with ε = 1/24 year for a fixed 12-month-per-year conversion. This does not cover all calendar month conventions.

| Assumptions | Upper bound on W in years² | Reaches 5,955.938? |
|---|---:|:---:|
| Exact common ages, sample SD | 5,903.903 | No |
| Half-month error, ignoring integer constraint on triplication | 5,956.336 | Yes |
| Half-month error, integer constraint included | **5,955.087** | No |
| Half of 31 days in a 365-day year, common offset unknown | 5,956.078 | Yes |
| Half-month error and population SD | 6,334.320 | Yes |

The first two relaxed rounding checks also failed to exclude the target, one by about 0.76 years² and one by 0.44. The [exact bound table](results/frozen.csv) includes a similar Cauchy bound with simple rational multipliers. It misses by 0.47. The improved calculation below exploits the repetition counts.

For one group let x denote its N centered baseline ages and e its N rounding errors, held fixed within each person. Let w denote multiplicities with sum n and A = diag(w) − ww′/n. The group variance sum is (x+e)′ A (x+e) and the shift from the original mean is w′(x+e)/n. Orient each group's shift in the direction needed to increase the gap, reversing signs as necessary. For any τ greater than the largest multiplicity, and μ ≥ 0, completing a square gives

    group variance sum + μ × oriented shift
    ≤ τ V + e′ A e + μ w′e/n + b′(τI−A)⁻¹ b/4
    b = 2 A e + μ (w/n − 1/N).

Here 1/N in the vector expression denotes a constant vector, and V is the appropriate Table 1 upper variance sum. The maximum over e of the original expression occurs at endpoints because it is convex. It suffices to count how many records of each repetition class carry each error sign. Using a diagonal inverse and one rank-one update gives the final quadratic form as

    Σ bᵢ²/(τ−wᵢ) − [Σ wᵢ bᵢ/(τ−wᵢ)]² / [n + Σ wᵢ²/(τ−wᵢ)].

The code computes these sums directly on count classes, with no age assignments. There are 12 control patterns and 1,088 case patterns. One class can be ruled out. If every represented case contributed exactly three copies of a frozen integer age, the case column of X′X would be divisible by three. Its determinant would then be divisible by three. The assumed determinant has remainder one. Excluding this class leaves 1,071 case patterns. This argument is specific to the integer design at the stated scale.

The post hoc choice μ = 174.35, control τ = 1.00306 and case τ = 3.012 gives a valid bound without requiring that these optimize it. Add the two upper bounds and subtract μδ. The final check uses rational arithmetic throughout. The 0.850-year² margin with nearest-month error is about 0.014% of W.

**Further precision check, 03:38:57.** If the two fitted means come from integer months defined relative to a known origin, the 11 and 48 denominators and fixed G force a one-month grid for the pair of means because 11 and 48 are coprime. The [grid check](results/month_grid.csv) varies the two mean penalties separately at every candidate pair in the central range, bounding both tails by affine functions. With ε = 31/730 years, the upper bound is 5,955.638 for a zero offset and 5,956.039 for a half-month offset. This post hoc check highlights the sensitivity to conventions. It cannot resolve what dates or conventions the analysts used.

**Current impact 3/10, potential 5/10.** High confidence in conditional arithmetic. Low confidence that all assumptions hold. More precise dates, changing age values, alternate units or determinants, population SDs, different records and other covariates can evade this argument. A positive-sounding identification of monthly age or visit updating would be too strong.

## P40 · Whole and fractional age in the within-case clinical correlations

**Forecast 03:30:08, first result 03:33:15, expanded check 03:40:31.** [P12 and P16](../partial/README.md) independently constrain correlations of a possible adjustment variable H with 14 integer functional items X, each scored from 0 to 4. If ordinary regressions added one predictor to an intercept and marker, the UCL protein–item block has n = 17 and the lab–item block n = 16. Assume raw integer scores, unweighted Pearson correlations, integer H after scaling, and no additional preprocessing changing this interpretation. For D(H) = n ΣH² − (ΣH)², the correlation denominator is √[D(H)D(X)] and the numerator is an integer.

Enumerating necessary covariance, sum and parity conditions through **7,000,000** yields exactly 34 candidate D(H) at n = 17 and 15 at n = 16. At tolerance 2×10⁻⁸, which covers the estimated loading errors, all are square multiples in these families.

| Block | Candidate D(H) families | Exact baseline years | Exact tenths of a year | Exact months |
|---|---|---:|---:|---:|
| Protein–item, 17 | 16,474m² or 32,948m² | 1 | 21 | 25 |
| Lab–item, 16 | 30,679m² | 0 | 9 | 10 |

The final three columns count candidates also passing the relevant baseline upper variance bound. Positive integer m is unrestricted within the scan limit. None of these families constrains continuous nuisance variables in general. The code generates possibilities from the largest absolute item loading r by noting that any admissible D(H) must lie near k²/[r² D(X)] for an integer k. It checks all 14 loadings with one common H sum residue modulo n and compares with the earlier exhaustive scan through 100,000. See [all candidate values](results/integer_candidates.csv).

For a subset of n distinct people, one age each, the centered baseline sum of squares cannot exceed V₁₉. Rounding the extra predictor by at most a years after a common offset gives upper limit (√V₁₉ + √n a)². At n = 16 whole years require at least 30,679/16 = **1,917.4375 years²**, while even a = 0.5 gives only **1,736.280**. Nearest and completed years both fit this error bound. At n = 17 the smaller 16,474 possibility survives.

A later visit can change this answer. Allowing different visit numbers among people, the ordinary triangle bound adds the norm of the elapsed intervals to √V₁₉. If there are at most 34 intervals averaging up to 13.5 months with SD up to 4.85, that additional norm is at most √[2(34 × 13.5² + 33 × 4.85²)]/12 years, because (x+y)² ≤ 2(x²+y²). If the table summarizes 17 person-specific means, use √[4(17 × 13.5² + 16 × 4.85²)]/12. Both bounds allow the n = 16 whole-year value. See [upper limits](results/upper_limits.csv).

A [common return number](results/common_visit_number.csv) permits tighter control because the common interval mean cancels. Under pooled interval summaries, add only √33 × 4.85/12 for the first return and √66 × 4.85/12 for the second. This excludes exact whole years for either common visit number, but rounding to a year again erases that particular exclusion. No assertion is made that the clinical data came from a return visit.

**Current impact 4/10.** High confidence under the integer-item and baseline model. The practical question is whether the reported age summaries, the clinical regressions and the case–control regressions refer to the same people, age convention and visits. The manuscript's explicit age adjustment statement concerns disease-versus-control analyses. It does not settle the within-case model.

## P41 · Conditional test if the 17 contributors were the 17 followed cases

**Forecast 03:41 UTC, result 03:41:26, sensitivity 03:43:02.** This section adds a substantially stronger assumption. Suppose all 17 protein–item clinical records were baseline observations on the 17 people with returns in Table 1, and that the case–control determinant in P32 was generated using age in months updated at each visit. Neither overlap nor the covariate is established.

For baseline age let V₁₇ be the centered variance sum in that subset. Repeating it up to twice more gives a baseline contribution at most

    A ≤ V₁₉ + 2 [17 V₁₇/19 + 2 V₁₉/19] = (23 V₁₉ + 34 V₁₇)/19.

This follows by centering at the full baseline mean and using the between-group sum of squares to bound the displacement of the subset mean. Without the shared-17 assumption that calculation imposes no positive lower bound on the clinical V₁₇. The [initial triangle bounds](results/conditional_lower.csv) are loose because they allow baseline ages to align completely with elapsed time. A baseline age cannot vary within person.

**Calculation with pooled intervals.** Write k for the number with two returns. The full set has 36+k records, hence 12 ≤ k ≤ 17 to accommodate 48. Adding all available records can only increase a centered variance sum. If the case–control age error is at most e years, the minimum true case variance required is

    J = [√(W − (√V₁₂ + √11 e)²) − √48 e]².

Let μ denote the average interval in years, bounded by U = 13.5/12. Interval deviations have norm at most r = √(16+k) × 4.85/12. Upper-bound the total case age variance by centering at the full baseline mean plus bμ. The baseline term is at most A. The elapsed-time norm is at most

    T = U √[17 + 4k − 2b(17+2k) + b²(36+k)] + φ r,

where φ = (1+√5)/2 is the operator norm for the map (x,y) to (x,x+y). For the cross term, sum each person's centered elapsed times first. For constant intervals the multipliers of μ are −b, 1−2b and 3−3b with counts 2, 17−k and k. Write v for that vector and v̄ for its mean. The interval-error map for this sum is (x,y) to 2x+y, with norm √5. The baseline deviations sum to zero across the 19 people. Thus

    J ≤ A + T² + 2 √V₁₉ [ U ‖v−v̄‖ + √5 r ].

Use b = 1.5 and minimize the resulting lower bound on V₁₇ over k. With half-month case–control error the result is **1,191.9295 years²**. A separate check projecting elapsed times onto person-constant directions gives 1,132.73. In that check the constant-interval squared norm after projection and centering is μ²[(17−k)/2 + 3k − (17+2k)²/(36+k)], and perturbations have norm at most √(5/3) r. The projected component alone enters the cross term.

The whole-year n = 17 option permits at most (√(16,474/17)+√17/2)² = **1,101.66** underlying years², including half-year rounding. Both lower bounds would exclude it. With monthly clinical ages and independent half-month rounding, the stronger bound leaves three D(H) candidates, 16,474 times 14² or 15² and 32,948 times 10².

**Strong alternative.** If Table 1 gives 17 per-person mean intervals, the two intervals for any person can be (1±f) times their mean, with f up to one. For a fixed mean the maximum variance over allowed first intervals occurs at endpoints by convexity. The code aggregates counts at these endpoints, substitutes the corresponding mean and deviation terms, and tries b from 0.4 to 2 in 0.02 steps. Allowing unequal intervals without further constraints lowers the V₁₇ bound to **935.49**. The contradiction disappears. A 45% imbalance limit gives 1,102.89 while 50% gives 1,090.30. These illustrative limits are not scheduling observations. See [sensitivity results](results/repeated_age.csv).

**Current impact 2/10, potential 4/10.** The more demanding test exposes precisely which cohort and timing assumptions matter. It does not identify the cohort overlap, prove a clinical model, settle the association signs across visits or reveal any missing person's information.

## Sources and replay

- [Tebbenkamp et al., JCI Insight 2024](https://insight.jci.org/articles/view/176383), [main PDF](https://pmc-oa-opendata.s3.amazonaws.com/PMC11383357.1/PMC11383357.1.pdf). Table 1 p. 3 reports baseline group sizes, ages and follow-up timing. The interpretation of those ages as baseline is an assumption. Figure 4 p. 7, follow-up discussion p. 8 and Statistics p. 12 distinguish clinical tests from case–control analyses. No participant ages, visit-level formula or interval denominator were supplied in those sections.
- [Supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), Fig4 A2:F1222 for the clinical blocks and Fig2 B.D+Fig3 A3:H5864 for P32. [P32 replay](../ucl_design/README.md) supplies D and L. [P12–P16](../partial/README.md) supplies the loading method and item-scale sources, including [Hashizume et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/), Results and Table 1.
- All results are necessary-condition calculations on aggregate quantities, conditional on source rounding and calculation choices. Counts describe model possibilities, with no probability assigned to any. The separate clinical and case–control blocks share a study, candidate markers and potentially participants. None is independent replication.

**Replay at 09:55 UTC.** The 49 integer candidates and six other tables reproduced. The maximum absolute difference in floating-point error bounds across two runs was below 10⁻¹⁴ with the same 2×10⁻⁸ tolerance.

Use Python 3.12 with numpy 2.3.5, scipy 1.17.0, pandas 2.2.3 and openpyxl 3.1.5. Preserve the sibling folders partial and traits. Run with assertions enabled.

    python frozen.py new-results
    python month_grid.py new-results
    python clinical.py /path/to/jci.insight.176383.sdval.xlsx new-results
    python visits.py new-results
