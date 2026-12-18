# B01–B02 | What did peripheral AR lowering preserve?

**Preliminary, AI-assisted · 18 December 2026 UTC.** Independent exploratory reanalysis of Lee et al., *Journal of Clinical Investigation* 2025, [doi.org/10.1172/JCI182955](https://doi.org/10.1172/JCI182955), [full text](https://pmc.ncbi.nlm.nih.gov/articles/PMC12578385/). Research evidence in symptomatic AR113Q male mice. This audit addresses measurement and interpretation. It provides no estimate of human therapeutic benefit.

**The defensible finding is a survival and structural signal with unresolved motor benefit.** Even very unfavorable assignments of fibers and junctions to animals retain evidence of directional structural improvement among measured mice. The strength of mouse-level statistical evidence varies widely. Grip and survival data cannot be joined using the public records. The next discriminating measurement is force in the muscle undergoing histology, linked to individual survival, target engagement and baseline force.

**Spinal expression.** [B03](B03.md) separates age resemblance, directional shifts and distance from healthy age-matched spinal tissue. [B04](B04.md) reconciles the underlying workbook. [Replay instructions](REPRODUCE.md).

## B01 | Survival, grip and animal linkage

At 01:45, after the article but before the source sheets, a blinded investigator expected an individual grip table and gave a complete death-ranked analysis a 45% chance of being possible. It predicted a treated win fraction above 0.60 conditional on linkage. Linkage failed at 01:46. The independent assessment was frozen by 01:52, before sharing results. See B01a for what can still be learned.

The [supporting values workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12578385.1/jci-135-182955-s017.xlsx) reproduces the [Fig. 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12578385/#F3) survival statistic. All seven recorded events occurred between weeks 27 and 34, soon after enrollment at week 26. Follow-up ends at 52 weeks. Absence of later events in the remaining animals cannot establish slower subsequent decline. No individual cause of death was assigned in this analysis.

| Recorded measure | AR113Q + AR-targeted ASO | AR113Q + vehicle | WT reference |
|---|---:|---:|---:|
| Alive at 52 weeks, Fig. 3D | 14/15 | 5/11 | 15/15 |
| Mean weeks alive over weeks 26–52 | 24.35 | 13.89 | 26.00 |
| Forelimb grip, Fig. 3E | 115.63 g (8) | 116.38 g (8) | 143.00 g (7) |
| Body mass, Fig. 3F | 24.52 g (8) | 25.65 g (7) | 32.49 g (7) |
| Large neurons per mm, Fig. 4B | 4,349 (5) | 3,618 (5) | 4,468 (5) |
| 52-week sequencing sample IDs also in Fig. 3D | 5/6 | 0/3 | 0/3 |

**Survival.** The difference in observed survival proportions is +47.9 percentage points (Newcombe–Wilson 95% interval +12.7 to +72.7). Three-arm log-rank χ² = 16.068 on two degrees of freedom matches the published 16.07. The pairwise mutant log-rank p = .00824 becomes .0247 under a three-comparison Bonferroni correction. Restricted mean survival differs by +10.46 weeks. All remaining mice were administratively censored at week 52, allowing a direct analysis of weeks observed alive. Exactly 149,226 of 7,726,160 label assignments give an absolute difference at least this large (p = .0193 under exchangeability). The week-52 Fisher test gives .0208. With one fewer untreated event it gives .0538. These tests use the same seven events and provide a sensitivity analysis of one result.

**Function.** The mutant treated-minus-vehicle grip contrast is −0.75 g (Welch 95% interval −12.52 to +11.02 g). This leaves room for meaningful effects in either direction. Methods specify maximum of five forelimb grips. Histology samples hindlimb tibialis anterior (TA). An unresolved question is whether muscle-specific force improved where structure improved. The count of neurons with soma diameter over 30 μm rises by 731.4/mm (Welch 95% interval +432 to +1,031), with all five treated animals above all five untreated mutants (two-sided exact difference-in-means permutation p = 2/252). More neurons crossing the size threshold can reflect larger somata. This endpoint cannot establish how many motor neurons survived.

**Linkage.** Eight untreated mutant grip observations cannot all represent the five survivors on the survival sheet. Additional cohorts are plausible. The body weight sheet has seven untreated mutant values although the caption states eight, and the published F = 39.40 reproduces from the seven values. Only the survival worksheet provides mouse IDs among the Fig. 3 outcomes. Numeric AR113Q vehicle labels span 3863–3964. Treated numeric labels span 4025–4590, plus two alphanumeric labels. The sequence of identifiers has no documented time interpretation. The authors report random assignment and similar arm-level repeat lengths. The identifier pattern and [Supplemental Table 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12578385.1/jci-135-182955-s010.xlsx) overlap motivate checking cohort, litter and acquisition dates. They do not overturn the reported assignment. Perfused spinal tissue and non-perfused muscle also have distinct collection requirements. Without an animal crosswalk one cannot derive a joint death-ranked motor outcome, an always-survivor estimate, or within-animal mediation from these sheets.

**Anabolic tradeoff.** In a distinct WT experiment, targeted versus non-targeting ASO gives a final recorded grip difference of −46.23 g (132.17 vs 178.40 g, −25.9%, Welch interval −73.63 to −18.84 g, n = 6 and 5) and TA weight difference of −15.14 mg (34.62 vs 49.76 mg, −30.4%, interval −20.08 to −10.21 mg). [Supplemental Fig. 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12578385.1/jci-135-182955-s008.pdf#page=12) and the S3B sheet show the last grip point at week 50. The main text says 52. TA weight is at 52. The authors already discuss a possible cost of reduced native AR activity. These data strengthen the case to measure it. Drug-specific or systemic effects remain possible. Distinct comparators, cohorts and ages preclude subtracting this WT difference from the mutant estimate or interpreting it as a genotype interaction. A common control and blinded same-muscle force measurements by genotype would resolve more than a pooled cross-experiment comparison.

Results and checks are in [B01_cohort_overlap.tsv](results/B01_cohort_overlap.tsv), [B01_survival.json](results/B01_survival.json) and [B01_outcomes.tsv](results/B01_outcomes.tsv). Cells marked with an asterisk assume columns track mice. S3B change is conditional on longitudinal alignment. S3E–F assumes five columns per arm represent five mice. The 4E and 4F workbook tabs correspond by description and F statistic to the published Fig. 4F and 4G RNA panels. The mouse-level analyses are exploratory. Welch intervals assume independent animals, and label permutation tests require exchangeability. Only the survival contrast marked Bonferroni uses multiplicity correction.

**Current impact 5/10.** High confidence in the counts and moderate confidence concerning which animals contributed. For model designers, pair survival with longitudinal force. The timing of all seven events calls for functional follow-up through weeks 27–34, in addition to the late readout.

## B01a | A survival-first composite can favor treatment even if every surviving treated mouse is weaker

**02:03–02:05 · Post hoc extension.** Use only the 26 mutant mice in Fig. 3D. In all 15 × 11 = 165 between-arm comparisons, score the treated animal 1 for surviving when the other dies, 0 for the reverse and ½ if both die. If both survive, compare function at 52 weeks, giving ties half weight. No function measurements need to be imputed to bound the result.

Treated survivors beat vehicle deaths in 14 × 6 = 84 comparisons. The six comparisons of deaths contribute another 3 win equivalents. The 14 × 5 = 70 survivor comparisons could all be losses or all wins. Even the worst case for function yields **87/165 = 52.7%**. The maximum is 157/165 = 95.2%. If deaths are ranked by time, the treated death is later than one of six controls. The interval becomes 51.5% to 93.9%. Each extreme is attainable under the survival information alone. The forecast of more than 60% stays unresolved.

These are bounds on the observed cohort, with no population guarantee. The comparisons reuse mice. One fewer untreated death would lower the worst-case fraction to 43.9% when deaths tie. No joint treatment effect is estimated. A composite can favor an arm by construction while concealing any ordering of function among survivors. **Impact 4/10.** High confidence in the arithmetic. In future experiments, show the survival and function components separately, including pre-loss measurements, even if a composite is primary. [Bounds and two one-event perturbations](results/B01a_survival_first.tsv).

## B02 | What can be recovered from histology without mouse labels?

**01:52–01:54 initial result and bounds, 01:57–02:01 sensitivity.** The earlier [ME-04 analysis](../../../molecular-evidence/) already distinguished pooled junctions from mouse replication. New here are constraints that survive *every* possible assignment and their failure under weaker assumptions. At 01:57, after the equal-count results, the investigator predicted a reversal would be feasible if each mouse contributed at least 95 of the 300 junctions.

### Full neuromuscular junction innervation

The [Fig. 4](https://pmc.ncbi.nlm.nih.gov/articles/PMC12578385/#F4) caption and Methods specify 100 junctions per mouse. Fig. 4C lists 300 values per arm. Taking these as complete implies three mice per arm. No measurements equal 20% or 50%, so >50% and ≥50% identify the same fully innervated junctions. The 4D sheet says 26 weeks in A1. Recomputing every bin from the 52-week 4C sheet gives exactly the counts shown in 4D, including 230 WT, 121 vehicle and 228 treated fully innervated junctions. The paper associates these three arms with 52 weeks.

The three-arm one-way ANOVA on the **900 junctions** yields F = 82.0044, matching the reported 82.00. This uses the continuous colocalization values. The published values are sorted within arms and contain no animal labels. We cannot recover the between-mouse variation from that statistic. The following bounds use the binary full-innervation counts and answer a different question.

| Quantity | Result for the measured animals |
|---|---:|
| Full innervation, treated vs vehicle | 76.0% vs 40.33% |
| Difference in equal-weight mouse means | +35.67 percentage points |
| Smallest possible difference in mouse medians | +4 points |
| Smallest gap after deleting one treated mouse | +23.67 points |
| Smallest gap after deleting one vehicle mouse | +15.50 points |
| Smallest gap after deleting any one mouse per arm | +3.50 points |
| Possible between-mouse standard error of mean difference | 0.33 to 38.77 points |
| Possible exact two-sided animal-label permutation p | .10 to .40 |

**Why the direction survives.** The treated excess is 107 fully innervated junctions. A single animal contributes at most 100. After deleting one per arm, even the least favorable remaining difference is 7/200. Similarly, the treated median must be at least 64/100, while the vehicle median is at most 60/100. No single mouse can account for the entire difference under these denominators.

**Why the precision remains open.** We enumerated all 469 sorted treated count triples summing to 228 and 1,160 vehicle triples summing to 121, with every entry between 0 and 100. Each of the 544,040 pairs can accommodate the remaining partial and denervated totals. These are feasible configurations, with no probability distribution assigned to them. At one extreme the triples are (76,76,76) versus (40,40,41). At the other they are (28,100,100) versus (0,21,100). The standard error formula is √[(s²ₜ + s²ᵥ)/3]. There are only 20 balanced label assignments among six mice, with complementary triples giving the same absolute effect. A two-sided exact p below .10 is impossible for this pairwise test. Neither a p-value range nor a standard-error range is a confidence interval.

**Sensitivity to endpoint and denominators.** The observed continuous colocalization difference is +19.05 points. Under 100 per mouse, dropping any single animal still leaves a positive difference, but removing one from each arm can yield −3.84 points. Grouping the bottom, middle and top 100 values into separate mice maximizes the between-mouse standard error at 19.54 points. Interleaving sorted observations every third value gives an example of 0.28 points. No mouse allocation can have a higher variance than consecutive blocks because the top one or two block means already maximize the respective partial sums of ordered means.

For the binary cutoff, a positive difference after arbitrary one-per-arm deletion holds throughout thresholds >c with c in [44.791, 46.4877) or [46.6997, 67.047) percent. These descriptive intervals use the same observations. If the 100-junction statement were approximate and each mouse contributed 95–110 junctions while each arm still contributed 300, the full-innervation mean advantage would remain at least +32.28 points. The deletion guarantee would fall to −1.58 points. The latter guarantee depends on the reported sampling balance.

### Muscle fiber size

The Fig. 3B,C sheet has 825 WT, 1,254 untreated mutant and 1,568 treated mutant fiber areas. The caption states three mice per arm and more than 100 fibers per mouse. For the bounds, each listed fiber belongs to one of those mice, every mouse contributes at least 101, and all analyzed fibers are represented. The individual mouse means are unknown.

| Tibialis anterior fiber area | Treated mutant | Vehicle mutant |
|---|---:|---:|
| Pooled mean, μm² | 1,603.80 | 702.88 |
| Smallest possible mean with mice weighted equally, μm² | 1,113.29 | 485.02 |
| Largest possible mean with mice weighted equally, μm² | 2,370.73 | 1,051.32 |

**Every admissible equal-mouse assignment favors the treated arm by at least 61.96 μm².** The upper bound is 1,885.70 μm². This is a finite-sample identification region, conditional on the recorded fibers. It provides no population lower bound. Using a minimum of exactly 100 instead of 101 still yields a lowest possible difference of +58.49 μm².

**Proof.** With N fibers and m = 101, a fiber from a mouse contributing n observations has equal-mouse weight 1/(3n). No weight exceeds 1/(3m) or falls below 1/[3(N−2m)]. The weight vector for mouse sample sizes (m,m,N−2m) maximizes every partial sum of weights sorted from largest to smallest. This follows from the upper weight bound through position 2m and the lower weight bound on the remainder. Pairing those largest weights with the smallest 2m sorted values minimizes the arm mean. Reversing the values maximizes it. Both allocations are feasible. An exhaustive ordered-size search independently confirms both end points.

**Could one mouse drive the fiber difference?** Yes, if measured fiber counts were very uneven. Dropping one treated animal permits a difference as low as −242.04 μm². Dropping one vehicle animal permits −167.76 μm². If the largest count in each arm were at most twice the smallest, the mean difference would remain at least +650.51 μm² and deletion of any one animal per arm would leave at least +140.86 μm². Under a threefold cap the latter minimum is +1.08 μm². These count caps are sensitivity assumptions. Obtaining the actual per-mouse fiber counts would narrow the range even without the original labels.

For each admissible ordered triple of sizes, contiguous sorted blocks attain any extremum of a linear contrast in the mouse means in some block order, by assigning the largest values to the largest per-fiber weights. This also covers leave-one means, where the discarded mouse has weight zero. Between-mouse variance is convex in the means and attains a maximum at a vertex of their feasible convex hull. A linear contrast exposes each vertex, so the same ordered-block search finds its maximum. The largest possible standard error for the treated-minus-vehicle mean is 802.03 μm². This bound need not coincide with the smallest mean contrast. The published Fig. 3C F = 424.7 does not reproduce from simple pooled one-way ANOVA on the three source columns (F = 1,800.78). The reason is unresolved. The arithmetic bounds do not use either F statistic.

[Identification results](results/B02_identification.json) · [Pooled checks](results/B02_pooled_checks.tsv) · [Fiber count sensitivity](results/B02_fiber_size_sensitivity.tsv) · [Junction count sensitivity](results/B02_count_imbalance.tsv) · [Threshold bands](results/B02_threshold_bands.tsv) · [Threshold grid](results/B02_threshold_grid.tsv)

**What would change the assessment.** Restore observation-to-mouse labels and cohort linkage, predefine a mouse-level structural endpoint and an outcome for animals lost before follow-up, and measure force in the phenotyped muscle. A positive within-muscle effect alongside the favorable structural direction would support functional preservation. A precise null or harmful force result despite improved structure would shift attention to contractile quality, regional effects, and loss of native AR signaling. A survival difference alone cannot separate these possibilities.

**Current impact 5/10.** High confidence in these observed-sample bounds conditional on the stated denominators. Low confidence in the missing joint distribution across mice. The caption and Methods were reread directly. The measured direction warrants a mouse-level validation with linked force and structure. It cannot justify a sample size based on the pooled variance.

## Reproduction

Use Python 3.12 with numpy 2.3.5, scipy 1.17.0, pandas 2.2.3 and openpyxl 3.1.5 in this directory. Run with assertions enabled. The scripts fetch the original public supporting workbooks from the National Library of Medicine and verify their SHA-256 hashes. Keep inputs outside the published folder.

    python src/b01.py --inputs ../lee-inputs --out ../lee-results
    python src/win.py --inputs ../lee-inputs --out ../lee-results
    python src/b02.py --inputs ../lee-inputs --out ../lee-results

Compare the outputs with [results](results/). Numerical linear algebra can differ in the final digits of the log-rank statistic. Source figure 4B and the workbook label neuron counts per mm. This report uses the printed units without independently establishing the physical denominator. The mouse labels in the analysis concern preclinical laboratory animals only. No human records were used.
