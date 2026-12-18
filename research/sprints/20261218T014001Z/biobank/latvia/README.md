# G16 · Which cases and denominators enter the Latvian rates?

AI-assisted exploratory analysis, 18 December 2026 UTC. **Five cases divided by either official male count near December 2020 give about 0.57 per 100,000.** The published 0.52 per 100,000 is consistent with dividing by half the reported total population. Whether that approximation was used is unknown. A separate case overlap matters more for interpreting annual incidence.

## The earlier denominator

[Lace et al.](https://doi.org/10.1212/NXG.0000000000000685), Statistical Analysis, Results and [Table 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9641966.1/NG2021017316t2.jpg), describe a molecular diagnostic survey covering 2008–20. They give five SBMA cases, point prevalence in December 2020 of 0.052 per **10,000 men**, and general population of 1,907,675.

A crude five-case rate rounding to 0.052 requires a denominator of 952,381–970,873. Even truncation requires 943,397–961,538. [Eurostat DEMO_PJAN](https://doi.org/10.2908/DEMO_PJAN) gives 1,907,675 residents on 1 January 2020, including 880,956 men. On 1 January 2021 there were 875,225 men. In rates per **100,000**, five cases give 0.568 or 0.571 respectively, versus 0.524 using half of 1,907,675. The two official dates bracket the stated month. A different vintage, population definition or calculation could matter. The difference is small compared with uncertainty from five cases.

## A timing check on the later hospital series

[Krutovs et al.](https://doi.org/10.1111/ene.70710), Methods and section 3.3, count seven men diagnosed in 2020–24. They explicitly link five to [Millere et al.](https://doi.org/10.3389/fneur.2020.586610), whose Study Participants section describes five men already diagnosed. That paper was submitted on 23 July 2020 and accepted on 23 December 2020. Its publication in January 2021 does not date the diagnoses. The relationship to the five in Lace et al. is unresolved. Adding these series would double count at least the five acknowledged overlaps.

If all seven diagnoses were first diagnoses in the stated five years and all five earlier cases were known by December 2020, **at least five of seven had to occur in the first year**. At most two could be new in 2021–24. With 3.486 million male person-years approximated from adjacent January population counts, two would give 0.057 per 100,000 per year for that shorter interval.

For a stress test, independent first diagnoses with constant rates per male person-year would allocate 20.12% of diagnoses to 2020. Conditional on seven, the chance of five or more in 2020 is 0.0048. This test was chosen after seeing the overlap. Changes in referrals or testing, a backlog, dependence among cases or counting a hospital admission after an earlier diagnosis could change the interpretation. There is no confirmed count of diagnoses before 2020 in this check. The test does not show a change in underlying disease incidence.

## Which uncertainty interval?

The later series uses 860,422 men on 1 January 2025. Seven divided by that denominator gives 0.814 per 100,000. The current Eurostat count of 862,924 gives 0.811. Both round to the reported 0.81. Dividing seven by the approximate 4.364 million male person-years across all five years gives the reported annual 0.16. With the same numerator, the ratio near five reflects the observation window and cannot establish disease duration.

| Per 100,000 | Reported 95% interval | Normal approximation | Exact central Poisson |
|---|---:|---:|---:|
| Point rate, paper’s denominator | 0.213–1.413 | 0.211–1.416 | 0.327–1.676 |
| Yearly rate, approximate exposure | 0.04–0.28 | 0.042–0.279 | 0.064–0.330 |

The methods mention Poisson intervals. The published endpoints are closer to the normal approximation. These calculations cannot establish the exact procedure. Neither form measures missed cases, censoring or referral bias.

**Next check.** Request the denominator source and date, aggregate first-ever diagnoses by year, previously diagnosed admissions, and the count alive and resident at the prevalence date. Separate symptom onset, clinical diagnosis and molecular confirmation.

Run `python3 latvia.py` offline to verify [rates](rates.tsv). Add `--write` to regenerate. The code inverts Poisson tails and checks the exposure calculation. Independent chi-squared quantiles reproduced all interval endpoints. [Forecasts](forecasts.txt) and [source ledger](sources.tsv) include timing and retrieval details. The initial hypothesis that the earlier cases predated 2020 could not be established. No relevant correction surfaced in the Crossref update fields or the targeted Europe PMC title search. Source for population counts © European Union, Eurostat, DEMO_PJAN, dataset updated 10 December 2026.

Current impact 3/10 for registry review. Potential impact 4/10 on comparisons across small series. Confidence 9/10 in the aggregate arithmetic, low in any unstated denominator or diagnosis chronology.
