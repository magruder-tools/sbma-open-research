# How many people could have done better?

**An aggregate result that can be checked by hand.** During the first randomized four weeks of MEXPRESS, the printed changes imply **four of ten improved on the ALSFRS-R with mexiletine and zero of ten with placebo**. One and three, respectively, declined. Across both periods, the tables permit a minority or a majority to have a more favorable change on mexiletine. The 20 participants cannot establish a response rate for a wider population.

The calculation uses whole-number scores, the stated group sizes, ordinary sample SDs and the paper's treatment sequence labels. It requires the same complete observations to contribute to the relevant rows. If scores were averaged over raters, transformed, imputed, or based on other denominators, these inferences need review. This is a derived comparison using published summaries. Any gain means a higher recorded score. The threshold has no claim to clinical importance. [Main Table 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC9639628/) · [supplementary Tables S4 and S6](https://pmc-oa-opendata.s3.amazonaws.com/PMC9639628.1/ACN3-9-1702-s001.pdf).

## Derive the first-period result

If S is the sum of n integer changes and Q the sum of their squares, then S = n × mean and Q = (n−1) × SD² + S²/n. Require that each value reproduces the rounded mean and SD. Here ordinary two-decimal reporting is sufficient.

| Source for changes | n | Mean | SD | Implied S | Implied Q |
|---|---:|---:|---:|---:|---:|
| S4, first-period placebo | 10 | −0.30 | 0.48 | −3 | 3 |
| S4, first-period mexiletine | 10 | +0.30 | 1.06 | 3 | 11 |
| S6, mexiletine in prior leuprorelin group | 5 | +0.40 | 0.55 | 2 | 2 |
| First-period mexiletine, remainder by subtraction | 5 | | | 1 | 9 |

* On placebo S = −Q, forcing every change to be zero or −1. Exactly three declines and no gains follow.
* All five with prior use were in the mexiletine-first arm (Table 3). In these five S = Q, forcing exactly two gains of one point and three unchanged.
* The remaining five have S = 1 and Q = 9. A single change of magnitude three cannot give sum one when all other changes must be zero. Nine unit changes would require too many people. Thus two changes have magnitude two and one has magnitude one. To sum to one, the larger changes have opposite signs and the unit change is positive. Two gains follow.

This yields four gains in ten versus zero in ten. The [independent frequency calculation](first.py) gives a two-sided Fisher P of .0867. Using the mean change contrast of 0.60 instead, **37,092 of 184,756** possible unrestricted assignments of ten per arm have at least this large an absolute contrast (P .201). Actual assignment was stratified by disease duration and repeat size. The original strata are unknown. The latter is a hypothetical randomization comparison, not the trial's test. This is an exploratory choice of endpoint and event. [Counts and enumeration](results/randomization.csv).

## What does the crossover add?

We ask whose observed score change was higher during mexiletine than during placebo. A smaller decline can count. Change in two periods can differ because of learning, disease fluctuations, measurement error, time, carryover and treatment. This quantity is not an individual causal benefit.

| Measure | Higher change on mexiletine, possible count out of 20 | First-period gains on mexiletine vs placebo, counts out of ten |
|---|---:|---:|
| ALSFRS-R | 7–13 using change summaries | 4 vs 0 |
| SBMAFRS | 4–15 | 3 vs 1–7 |
| Cold ten-second cycles | 8–17 | 9–10 vs 4–9 |
| Room ten-second cycles | 6–18 | 7–9 vs 2–9 |

These are integer bounds from change summaries in S4 and S6. For both cycle counts, we permit the equivalent of one intermediate rounding step. The two discrepancies are documented below. [All counts](results/count_bounds.csv) · [first-period ranges](results/first_period.csv).

For the ALSFRS-R only, we independently imposed all four **baseline and follow-up** score ranges, sums and sums of squares as well. This restricts the range to **8–13** with a larger change on mexiletine, 1–4 with a larger change on placebo, and 4–10 ties. From two to seven can be at least two points ahead on mexiletine. Endpoints of different intervals need not coincide. A descriptive paired sign P can vary from .0034 to .227. The actual value is unidentified. [Independent check](results/baseline_check.csv).

### Rounding matters

The ALSFRS-R and SBMAFRS **change** moments all fit ordinary rounding to two decimals. For two cycle-change SDs the nearest sample SDs are 2.674987 and 3.224903 versus printed 2.68 and 3.23. Both fit rounding first to three decimals then to two with upward half rounding. The stronger ALSFRS-R baseline check also needs a 0.0055 margin for the period-two placebo follow-up SD (implied 4.90465 approximately versus printed 4.91). These sensitivities do not establish the authors' rounding process. [Precision report](results/count_precision.csv) · [methods](methods.md).

### The next study's screening window

The newer trial requires a screening ALSFRS-R of 24 to 42. As a thought experiment, require that range at first baseline in the old study. All ten placebo participants and six to ten mexiletine participants fit. With complete integer moment assumptions, between one and four of the four mexiletine gains are retained and the first-period raw mean difference lies between 0.30 and 1.02 points. This is a sensitivity to a single score restriction. It is neither a forecast nor identification of who would have enrolled. [All possibilities by retained size](results/window.csv) · [trial differences](parallel.md).

**Most useful confirmation.** The original team could report the numbers with increases, no change and decreases on each scale at four weeks by first randomized arm and the paired changes across periods. The scale totals alone do not reveal which activities changed or whether the differences were meaningful to the people assessed.
