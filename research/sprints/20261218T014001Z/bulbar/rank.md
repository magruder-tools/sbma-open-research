# W08 | Who gets missed if a swallowing study starts with three questions?

AI-assisted, preliminary · Human evidence · 18 December 2026 UTC · **Exploratory cohort comparison**

A full score on three bulbar questions did not rule out a large initial residue on swallowing imaging. Among 111 people with SBMA, **four of the 12** removed by the high-residue rule had maximum scores on those questions. All 12 were in the two lower bands of the 13-item Norris Bulbar Score (NBS), which together contained 65 people.

**Study implication.** A study that invites only people reporting difficulty on the shorter measure could miss informative examinations. Include some participants with maximum scores. Collect both measures during standardized imaging before considering either as a way to select participants. None of this establishes a safe threshold for eating or a test of aspiration.

## How the groups were recovered

The three revised ALS functional rating scale (ALSFRS-R) items cover speech, salivation and swallowing, with a best total of 12. The NBS has a best total of 39. [Hashizume et al. 2017, methods and Figure 4C–F](https://pmc.ncbi.nlm.nih.gov/articles/PMC5742386/#g004) reported somewhat stronger correlation of initial residue with NBS (−0.299) than with the ALSFRS-R items (−0.243). I checked counts printed on both sets of boxplots and subtracted the retained from the full counts in each score band. In the Japanese [G100 clinical overview, pp. 29–30, Figures 2.5.4-2 and 2.5.4-3](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_G100_1.pdf#page=29) I repeated this for the JASMITT-06DB baseline and checked the 111-person series.

| Source and score, ordered from poorer to better | All counts | Removed by high residue | Grouped AUC |
|---|---|---|---:|
| 06DB ALSFRS-R bulbar, 0–8, 9, 10, 11, 12 | 5, 33, 49, 58, 50 | 2, 10, 12, 5, 1 | 0.743 |
| 111 series, same five bands | 10, 15, 16, 29, 41 | 3, 3, 0, 2, 4 | 0.606 |
| 111 series, NBS 0–33, 34–35, 36–37, 38–39 | 46, 19, 31, 15 | 9, 3, 0, 0 | 0.746 |

Here AUC counts the fraction of removed versus retained pairs where the person removed had the poorer score, counting ties as half. It measures ordering using the plotted bands. In the 111 series, inviting everyone with an ALSFRS-R bulbar score below 12 selects 70 and includes eight of the 12 high readings. Inviting those with NBS at most 35 selects 65, including all 12 but also 53 below the high-residue rule. The latter cutoff was noticed after seeing the plot.

The paper describes removing initial residue **over** 50%. G100 uses **at least** 50%, even for the same 111 series. We use the group removed by the panels. The first score bands follow the paper's text where the plot lettering is ambiguous. Subtraction assumes nested groups and unchanged clinical scores between panels. [W09](nesting.md) illustrates why that assumption needs checking in other analyses of the trial.

Ten members of the 111 series were associated with 06DB in [G100 p. 26](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_G100_1.pdf#page=26). There is no independent replication here. The [airway analysis in W01](swallow.md) uses the same series. The images and functional scores are cross-sectional, so this cannot show which measure responds faster to treatment.

## Two challenges to the apparent NBS advantage

**Unobserved pairing.** The difference of the two grouped AUCs in the 111 series is 0.141. The joint distribution of the two scores is unavailable. The code computes each score band's rank against the opposite group, separately among the 12 removed and 99 retained. Pairing those ranks in the same order or reverse order bounds the covariance and hence the paired DeLong standard error. Even the narrowest approximate 95% interval includes zero (−0.016 to 0.297). The widest is −0.122 to 0.403. These are large-sample approximations with only 12 high readings.

**Age.** [Figure 3B–C](https://pmc.ncbi.nlm.nih.gov/articles/PMC5742386/#g003) gives four age groups of 31, 26, 28 and 26, youngest to oldest. Subtraction gives 2, 1, 2 and 7 high readings. Older age alone has grouped AUC 0.699. For an exact sensitivity calculation, suppose the observed number of high labels in each age band is distributed uniformly within that band under a null of no additional relation to NBS.

* Ignoring age, the one-sided probability that all 12 high readings are in the 65 with NBS ≤35 is 0.00102. Across 10,491 compatible age-by-threshold tables, the largest conditional probability is **0.0221**. These are hypergeometric sampling probabilities. Multiplying the larger one by three for the three visible choices of NBS boundary alone gives 0.0662. Additional outcome and analysis choices remain.
* For grouped NBS ranks, the largest conditional tail is **0.0686**. The optional C++ calculation searches all compatible allocations of the two poorer bands by age. The doubled midranks of the four bands are 47, 112, 162 and 208. The observed high group of nine in the first and three in the second band is 195 above the minimum possible doubled rank sum. In a tail that small, at most one high observation can come from either of the two better bands. Assigning the third band rather than the fourth therefore increases the tail count linearly. Sorting those increments maximizes the count over the remaining allocations. The Python script independently checks the maximum's value by direct convolution for an illustrative table.
* If the proportion scoring poorly must rise or stay flat with increasing age at the lower two cutoffs, the maximum becomes 0.0513. Applying that restriction at every cutoff gives 0.0471. These restrictions are optional and were chosen after seeing the unrestricted maximum. Actual score-by-age counts would be preferable. Age within bands and other confounding remain.

## Decision and chronology

**Current impact 5/10.** High confidence in the conditional count differences, limited confidence in the ranking outside this series. **Potential 6/10** if a separate prospective sample confirms incremental information beyond age and the three-item score, especially concerning repeat swallowing, food avoidance or airway entry. The smallest helpful release is a grouped age-by-NBS table split by the high-reading rule, with the ALSFRS-R ceiling and airway label also tabulated where disclosure limits allow.

All forecasts below followed initial reading of related material and are exploratory. Times are UTC on December 18.

* **02:31:45.** After text recognition and before visual checking I expected weaker ALSFRS-R discrimination in the 111 series than in 06DB. Confirmed descriptively.
* **02:55:11–02:56:40.** Knowing the reported correlations, I expected the NBS AUC to lie between the two ALSFRS-R results. It slightly exceeded both. After seeing the counts I forecast the age-conditioned binary maximum between 0.01 and 0.05, the rank maximum above 0.05 and a paired interval including zero. All held.
* **02:57:35.** I expected NBS to correlate more strongly than ALSFRS-R bulbar with SBMAFRS bulbar. [Hashizume et al. 2015, Tables 4–5](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/#T4) showed the opposite (0.801 versus 0.873). The predicted comparison of 48-week responsiveness lacked separate ALSFRS-R bulbar changes there. A [2025 observational analysis, Table 2](https://link.springer.com/article/10.1007/s00415-025-13509-y/tables/2) likewise reports overall ALSFRS-R and NBS with differing denominators.
* **03:22:16.** I expected monotonicity at the lower two NBS boundaries to reduce the rank maximum below 0.05. It did not.

Run `python3 -B rank.py` with Python 3.10+ and no packages. The optional exhaustive check uses `c++ -O2 -std=c++17 nbs_age.cpp -o nbs_age` then `./nbs_age`.

[Code](rank.py) · [Expected output](rank-results.txt) · [Optional search](nbs_age.cpp) · [Search output](nbs_age-results.txt)
