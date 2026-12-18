# The five-case rule explains direction better than it explains volume

**G11c–e · 18 December 2026, 08:04–08:12 UTC · AI-assisted and preliminary.** Same UK Biobank preprint, [source tables and definitions](README.md#g11a--who-contributes). These comparisons use aggregate diagnoses among algorithmic repeat calls. They cannot validate the calls.

**More codes survive the rule than a simple random draw would predict.** The AR rows contain 663 person–code pairs across 84 eligible codes. These are distinct people within each diagnosis. The same person may be counted under many diagnoses. A count of pairs cannot be interpreted as a count of visits, new illnesses or patients. Differences in recording opportunity could account for much of the apparent excess.

## G11c · Compare loci at the same number of carriers

Take a simple random subset of 106 calls per locus from the complete-case frame. A diagnosis with fewer than five carrier cases cannot reach five in any subset. We can therefore compute the **mean over all such subsets** even though many small cells are absent, conditional on exhaustive reporting above the gate. Keep the same eligibility rule in each subset.

| Locus | Available calls | Expected eligible codes | Expected person–code pairs retained | Pairs outside R and Z |
|---|---:|---:|---:|---:|
| DMPK | 324 | 105.3 | 906.9 | 555.5 |
| AR | 106 | 84.0 | 663.0 | 381.0 |
| CNBP | 290 | 79.5 | 644.0 | 402.7 |
| NIPA1 | 458 | 77.0 | 604.3 | 396.5 |
| ARX | 216 | 62.2 | 512.4 | 339.0 |
| Uniform draw from S7 margins | — | 65.1 | 512.3 | 318.5 |

For a code occurring among k of m carriers, draw n without replacement. If X is the hypergeometric count, add P(X≥5) to the expected number of eligible codes. Add (nk/m) × P(Y≥4) to the expected number of retained pairs, with Y hypergeometric on m−1, k−1 and n−1. The latter identity follows by tagging one success in turn. It needs no independence across codes. [All 858 settings](results/thinning.csv) include the wider S2 counts combined with S7 column G as a sensitivity to the choice of frame.

The AR total is second among 15 loci with at least 106 calls, higher than anticipated. But AR is a single observed group compared with means over larger groups. **This rank does not establish a higher clinical burden.** At 96 per locus, AR is second by mean retained pairs, at 77 third, at 50 and 43 fourth. Eligible loci also change. At 106, excluding R and Z moves it to fourth. Carrier overlap, age, sex, diagnosis linkage, coding practices, call specificity and disease severity could all differ. DMPK was chosen as a positive comparator after reading the preprint’s headline findings. It cannot validate AR.

### Which codes matter?

The other 18 S7 loci together supply a comparison set of 4,225 code margins, including every AR code. In a draw of 106 from 484,561, the following are expectations under uniform sampling conditional on those margins. Our [eligibility calculation](README.md#g11b--the-gate-and-the-apparent-direction) checks each complete-case column H count.

| Category | Observed eligible codes | Expected | Observed pairs | Expected |
|---|---:|---:|---:|---:|
| R and Z | 37 | 26.2 | 282 | 193.9 |
| All other chapters | 47 | 38.9 | 381 | 318.5 |
| All codes | 84 | 65.1 | 663 | 512.3 |

R covers symptoms and findings and Z covers health status and contacts. Together they account for **88 of 151** pairs above the reference expectation. These codes can represent real SBMA manifestations as well as medical contacts. A greater contact rate could also increase other diagnoses. Raising the eligibility threshold to ten still gives 219 pairs vs 181. The relative excess does not consistently shrink as the threshold rises. The R/Z contrast was proposed after the overall counts and before the category totals. [All chapter checks and thresholds](results/by_gate.csv), including an additional post hoc exclusion of K and N.

**Impact 4/10.** High confidence in the subsampling means under the reported eligibility mechanism. Low confidence in a biological ranking. Potential 7/10 if a predeclared SBMA phenotype remains enriched among verified carriers after matching observation intensity and using independent controls.

## G11d · Change which codes get examined

Fix a list using total code prevalence, before looking at whether each code meets the five-carrier rule. For each missing row allow 0 to 4 cases among carriers, assuming no other reason for omission. These sets are nested. The prevalence margins include AR carriers and are external to selection by their count only in the limited sense that all margins also appear in other loci.

| Expected in a draw of 106 | Codes | AR rows present | Crude upward | Observed pairs incl. possible missing cells | Expected pairs without gate |
|---|---:|---:|---:|---:|---:|
| ≥5 | 44 | 41 | 27 | 398–410 | 367.5 |
| ≥7 | 19 | 19 | 10 | 228 | 214.3 |
| ≥10 | 7 | 7 | 4 | 121 | 113.5 |

[All thresholds 5–15](results/by_prevalence.csv). The crude sign skew is weaker among common codes. The adjusted estimates still point upward in six of the seven most common comparisons. These seven were defined by the ≥10 rule before examining their counts.

**Could completely unseen diagnoses account for the difference?** S1 lists 12,262 diagnoses and 6,820,168 distinct person–code pairs in 489,727 participants. S7 supplies 4,225 codes totaling 6,635,247 cases across code margins. If these are comparable counts in the full sample or its stated subset, the missing 8,037 codes have at most 184,921 pairs in the smaller frame. For an unseen code with K cases, maximize P(X≥5)/K over K = 1,…,184,921. The maximum is 0.00002645 near K = 28,952. Multiplying by the available pair budget adds at most **4.90 expected eligible codes**. Counting even pairs below the gate adds at most **40.46 expected pairs**. These bounds cover missing margins under the stated sampling model. They give no bound on the observed enrichment from selection of people or coding.

**Dependence is the harder problem.** If code indicators were independent, a Poisson-binomial calculation gives P(at least 84 eligible) ≈ .000223. That independence assumption has little clinical plausibility. With no dependence assumptions one conservative bound is .7035. To see this, discard the 36 largest entry probabilities. At least 48 others must qualify, so divide their expected count by 48. This bound is loose and is not an estimated probability. [Missing margins](results/omissions.csv) · [Dependence check](results/dependence.csv).

**Impact 4/10** for genetic association study design, high confidence in the mathematical bounds with aligned definitions, low for the exchangeability assumption. Potential 6/10 with permutations retaining the full within-person code patterns.

## G11e · Can a general increase in recording explain the excess?

After seeing the overall and common-code results, we designed a sensitivity calculation. Suppose a code is observed with probability p. More opportunities for recording might change this to **1 − (1 − p)ᵐ** for multiplier m. This is a simple model of a common difference in the chance of observation. It does not distinguish disease from care patterns.

Choose m to reproduce the total of 398–410 pairs among the 44 common codes. This gives **1.088–1.123**. Then use a binomial approximation with 106 draws to predict how many additional pairs would pass the gate in the *other* codes. Marginal binomial expectations are sufficient for the mean. A sensitivity to correlated code histories is needed for variability.

| Less common codes | Observed pairs passing the gate | Base expectation | After common multiplier | Remaining excess |
|---|---:|---:|---:|---:|
| All | 265 | 169.6 | 211.1–228.5 | 36.5–53.9 |
| R and Z | 130 | 73.7 | 91.1–98.3 | 31.7–38.9 |
| All others | 135 | 95.8 | 120.0–130.2 | 4.8–15.0 |

A multiplier of 1.19 would be required to match the 265 pairs exactly in expectation. With the common-code fit, **44–62%** of the lower-frequency excess is accounted for. The pre-calculation guess of more than half was fragile, while at least 25 unexplained pairs remained as anticipated. Alternative calibrations using expected counts ≥7 and ≥10 account for 35% and 41% respectively, in different complements. Scaling odds or risks gives similar qualitative results. [All 27 settings](results/opportunity.csv). All of these calculations involve the same people, even when the sets of codes are disjoint.

**Impact 4/10.** A reason for investigators to include encounter frequency and broad symptom recording as controls. Moderate confidence in model sensitivity, low in any attribution of the residual. Potential 6/10 if linked encounter and genotype validation can distinguish increased medical contacts from a specific clinical phenotype.

## Reproduction

See [inputs and software](README.md#reproduction). Run `python -B src/compare.py` and `python -B src/exposure.py`, optionally followed by the path to the v1 workbook. [Subsampling and bounds](src/compare.py) · [Opportunity model](src/exposure.py). Cross-checks use direct integer hypergeometric sums. The full workbook is downloaded from the public source and is not redistributed.

[What if some people accumulate many more diagnoses?](dependence.md)
