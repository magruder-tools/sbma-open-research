# X06–07 · Which mouse outcomes hold up without the RNA list?

**AI-assisted, exploratory reanalysis of a mouse experiment · 18 December 2026 UTC**  
[Source and methods](methods.md) · [Citation check X05](citations.md) · [Separate RNA concern M05](../muscle/M05.md)

**Repeat the rotating-rod experiment with the time contrast specified in advance.** The most consistent motor finding is a divergence between earlier and later weeks in the same 17 mice. It is sensitive to the scope of the statistical search. The apparent precision of a late hanging-wire result depends heavily on pooling information across weeks when every animal reached the time limit. Weight shows the strongest statistical evidence at individual weeks. Weight alone cannot establish stronger muscle.

This changes how to read [Prakasam et al., Fig. 8](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig8). Neither discarding nor accepting the separate Fig. 7 gene list resolves the motor observations. We found no animal key linking the two panels.

![Three sets of mouse trajectories. Weight separates at weeks 9 and 11. Wire times cluster at 60 seconds early and spread later. A rotarod advantage emerges as mice age.](results/outcomes.svg)

## X06 · The contrast at a single age

Both mutant groups were observed for up to nine weeks, eight treated and nine saline. We compared their means and enumerated every reassignment of the group labels among observed animals at each age, preserving group sizes. The two-sided P value counts assignments with at least as large an absolute difference. All calculations assume the mice are exchangeable under the sharp null. Cage or litter assignment and selective missing tests could matter.

| Outcome | Week | Treated minus saline | Published P | P using pooled error¹ | Exact P at that age | Holm P, 27 comparisons |
|---|---:|---:|---:|---:|---:|---:|
| Weight | 9 | +1.80 g | .008 | .0170 | .000165 | .00444 |
| Weight | 10 | +1.26 g | .081 | .0931 | .00679 | .170 |
| Weight | 11 | +1.46 g | .045 | .0519 | .000411 | .0107 |
| Wire | 12 | +11.14 s | .058 | .0575 | .313 | 1 |
| Wire | 13 | +20.17 s | .001 | .00107 | .0807 | 1 |
| Rotating rod | 9 | +49.62 s | .036 | .0363 | .0137 | .330 |
| Rotating rod | 10 | +47.52 s | .045 | .0448 | .0402 | .924 |
| Rotating rod | 11 | +45.08 s | .057 | .0568 | .0977 | 1 |

¹ Ordinary two-way ANOVA followed by within-week contrasts using one residual variance per outcome. The printed weight values remain unexplained. [Every week](results/weeks.csv) · [Implied variances](results/caption.csv)

**Why the hanging-wire tests disagree.** Through week 8 all 17 mice held for the full 60 seconds. Those four weeks contribute 60 residual degrees of freedom and zero within-group squared error. Week 13 contributes 14 such degrees of freedom and about 32% of the entire squared error. The pooled mean square is 143.2 s². At week 13 alone it is 442.5 s². The pooled calculation effectively narrows the comparison using many much less variable measurements. This also treats weekly records from the same mouse as independent.

The week-13 mean times are 37.3 s in seven treated animals and 17.1 s in nine controls. The exact tail includes 923 of 11,440 assignments. The Welch 95% interval for the difference is −6.6 to +46.9 s, an approximation with small groups and a ceiling. A rank test with exact label assignments gives P = .215. Setting the missing treated result to 0 or 60 s leaves a mean benefit of +15.5 or +23.0 s, with nominal exact P = .168 or .043. These are two stress cases. The reason for the missing test is unknown.

**Weight points the other way statistically.** Earlier dispersion was greater. At weeks 9 and 11, only 4 and 10 of 24,310 assignments, respectively, produced differences this large. The six group means for weeks 9–11 match independently read squares in the published plot within 0.14 g. No common residual variance reproduces all three printed weight P values using these differences, group sizes and 134 residual degrees of freedom. Unknown data changes, analysis choices or transcription could explain this. A treatment difference in growth, appetite, body composition or hydration would have different implications for motor disease.

**Current impact 6/10.** High confidence in the comparisons and the reconstruction of five pooled motor P values. Lower confidence in what the study's original analysis actually did and in biological attribution. Researchers assessing this co-regulator strategy can separate evidence for a transient weight difference, coordinated performance and wire endurance.

## X07 · The same animals over time

The article places disease onset around week 8 in this model. We inspected the weekly results first, then explored contrasts. All 17 mutant mice have complete rotating-rod scores through week 12.

| Mean rotating-rod time | Weeks 5–8 | Weeks 9–12 | Within-animal change |
|---|---:|---:|---:|
| Eight treated | 120.49 s | 139.14 s | +18.65 s |
| Nine saline | 116.48 s | 92.78 s | −23.70 s |
| Difference | +4.01 s | +46.36 s | **+42.35 s** |

* Seven of eight treated mice and two of nine saline mice improved. The absolute mean change contrast is matched or exceeded in 25/24,310 labelings, nominal P = .00103. The mean difference over all eight weeks pooled within mouse instead gives P = .213.
* Omitting any single animal leaves +37.1 to +47.0 s. Dropping one week from each period leaves +31.4 to +52.0 s across 16 choices. Omitting the first four treated animals in numerical order leaves +40.8 s. This last exclusion was chosen after seeing the order of the identifiers.
* In a scan of every mean window and early/late split across the three outcomes using complete weeks, the simultaneous tail is **.0271**. Retaining all weeks and moving the missing tests with their animals gives **.0460** for the split after week 8. Across a broader search using both missingness rules and rank scores, the complete-week result gives **.0595**, or .0515 if the animal-level contrasts themselves are ranked. See [the search definitions](methods.md#accounting-for-the-search). These are alternative sensitivity families. Searching the families was itself exploratory.
* The published summary does not give the allocation blocks. As a deliberately unfavorable test, requiring balance to match the observed assignments within short runs of adjacent mouse IDs can leave as few as two permissible assignments. There is no evidence that these runs are real blocks. The [35 sensitivity scenarios](results/blocks.csv) show why the original assignment scheme matters.

**Current impact 5/10, potential 7/10.** Moderate confidence in the observed divergence. Low confidence that this exact magnitude or timing will repeat. All measurements came after dosing. Learning, coordination, growth and fatigue could all affect rotating-rod latency. A replication should record pretreatment performance if feasible, the actual assignment unit, wild-type trajectories, test caps and missingness reasons. Use a fixed time contrast plus an independent measure of force. This experiment cannot establish a change in human function.

## Other panels remain informative

* **Fig. 8B.** Four animal percentages per mutant arm give oxidative-fiber means 37.19% and 49.29%. The two-sided equal-variance t test yields .0572 and an exact permutation gives 4/70 = .0571. The panel displays .05. The source sheet says 7 weeks while the caption says 8. The numbers of fibers characterize the breadth of the sampling within animals.
* **Fig. 8C.** The published three-group ANOVA F statistics reproduce for Musk, Myog and Ncam. Two-group permutation comparisons of mutant arms give .00699, .00699 and .0239, respectively. Counting all three plus the fiber result gives Holm values of .0280, .0280 and .0478. The Myog row contains seven values per mutant arm and the statistical sheet's residual degrees of freedom agree with those counts. The general caption gives nine and eight. Selection of interesting markers and uncertainty about which specimens were used remain important. [Numbers](results/adjacent.csv)
* **Fig. 8D** shows protein bands from three mice per arm. No quantitative effect was calculated here.

The qPCR changes offer a separate reason to investigate the three markers even though their directions disagree with the deposited RNA-seq contrast. A shared specimen map would tell us whether to expect agreement. Neither favorable behavior nor qPCR can validate an entire transcriptome comparison.
