# G15 · Identical annual code counts can hide different entry patterns

AI-assisted exploratory analysis, 18 December 2026 UTC. **The same four annual counts and two apparent incidence counts can describe either 185 or 147 people first recorded in the last two years.** This is an artificial example showing why a rule for returning patients matters. The actual rule used in South Korea was unavailable from the abstracts.

## What could be checked

[Park and Park, EAN 2023, EPO-404](https://www.ean.org/fileadmin/user_upload/ean/congress-2023/EAN2023AbstractBook.pdf#page=587), printed page 580, reports 294 people with a G12.25 code in 2016–19 and a 2019 prevalence of 0.8 per 100,000. [Park, Kang and Park, 2023](https://pubmed.ncbi.nlm.nih.gov/37389590/) report mean incidence of 0.36 per 100,000 men over 2018–19 and prevalence of approximately 0.46 over 2016–19. The publisher provides a [subscription preview](https://doi.org/10.1007/s00415-023-11842-8). Only the journal abstract was checked.

The two abstracts share three comorbidity percentages. Under rounding to the nearest tenth of a percent, **294 is the smallest common denominator** for 99.7%, 90.5% and 88.4%. The matching counts are 293, 266 and 260. The next possible denominator is 327. This supports investigating an overlapping sample. Other denominators, including outcome-specific denominators, remain possible.

For transparent external denominators, subtract World Bank [female](https://data.worldbank.org/indicator/SP.POP.TOTL.FE.IN?locations=KR) from [total](https://data.worldbank.org/indicator/SP.POP.TOTL?locations=KR) population. The four male counts run from 25,658,061 to 25,881,248. They need not equal insured counts or the paper’s denominators.

* **Denominator check.** With 51,764,822 residents, any 2019 crude rate rounding to 0.8 requires at least 389 people, exceeding the entire four-year total. Using the male population allows 195–219. A restricted or standardized rate could behave differently.
* **Time window check.** The four-year union of 294 divided by the final male population gives 1.14 per 100,000. It cannot be read as a single year’s count at either quoted rate.

## A conditional reconstruction

Suppose all 294 are distinct eligible men. Count each once per calendar year with the code, use the external male denominators above and interpret 0.46 and 0.36 as unweighted means of the respective yearly rates. Round final values to the published precision. This is one feasible reading. The abstracts alone cannot establish any of these details.

| Artificial aggregate | 2016 | 2017 | 2018 | 2019 |
|---|---:|---:|---:|---:|
| Coded that year in both examples | 73 | 89 | 108 | 205 |
| Coded after two clear years in both | — | — | 73 | 112 |
| First seen in A | 73 | 36 | 73 | 112 |
| First seen in B | 73 | 74 | 73 | 74 |

Both examples give 0.46030 average annual prevalence, 0.35780 average apparent incidence and 0.79208 in 2019 per 100,000 men. In A, 38 people with codes only in 2016 and 2017 and 38 with codes only in 2019 can be redistributed into two equal groups, one coded in 2016 and 2019, the other only in 2017. The 2019 returners in B still qualify after two clear years. All annual counts, the four-year union, both apparent new counts and even the number coded in just one year remain unchanged.

If incidence instead means first appearance anywhere in this four-year window, the rounded mean requires 184–188 first appearances in 2018–19. An illustrative independent timing model allocating each of 294 appearances in proportion to male population exposure gives probability 0.000012 of at least 184 in the last two years. That model assumes stable coding and independence. Example B shows why it cannot establish a change in disease onset.

## How much annual overlap is required?

The 2019 count alone implies 75–99 of the 294 lack a code that year. At least **108 and at most 235** can have a code in just one year, including 2019. These counts say nothing about deaths or symptom duration.

To check this bound, let S be the sum of the four annual counts. With S = 468, allocating 195 to the last year and the rest to the smallest earlier denominator gives a maximum mean of only 0.45436. At S = 481, allocating 219 to the last year and the rest to the largest earlier denominator gives a minimum of 0.46534. Hence 469 ≤ S ≤ 480. If X people occur once, all others contribute between two and four years. Thus 588 − S ≤ X ≤ (1,176 − S)/3. [Constructed examples](examples.tsv) attain both integer endpoints even with first appearances counted as incident. Letting every male denominator vary by up to 5% gives conservative outer bounds 83–244.

**What would resolve it?** Report yearly unique people by sex, the four-year union, the count returning after a gap, code validation and the exact denominator, lookback and annual aggregation rules. Entry into a claims series, first diagnosis and symptom onset may occur years apart.

Run `python3 claims.py` offline to check the saved examples with exact fractions. Adding `--write` regenerates them. Each four-digit pattern indicates years with a code, starting in 2016. All patterns are synthetic aggregate counts. [Forecasts](forecasts.txt) and [sources](sources.tsv) record timing. The EAN ledger identifies only byte ranges needed to extract the public conference page with pypdf 6.21.4. World Development Indicators data © World Bank, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), source update 16 December 2026.

Current impact 3/10 for research on administrative data. Potential impact 5/10 on comparisons across registries. Confidence 9/10 in the conditional arithmetic and low in applying this model to the study without its full methods.
