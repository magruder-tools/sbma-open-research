# B06 · Checks from aggregate constraints

Reproduce from this directory with Python 3.10 or later. The first script uses the standard library. The second was checked with NumPy 2.3.5 and SciPy 1.17.0. Each accepts an optional output directory as its only argument. Inputs are transcribed public aggregate summaries. No network access or person-level files are needed.

```sh
python src/endocrine.py
python src/feasibility.py
```

All checks assume ordinary arithmetic means and SDs. Intervals include the full half-unit at the last printed decimal, with widening where noted. Conversion factor a runs from 1000/288.4244 to 3.47, enclosed in [3.467, 3.47]. The original means are drawn from 29 T and 28 LH measurements. Assume that exactly one T lacks a paired LH measurement. Any replacement of specimens, visits, analytic populations, aggregation rules or formula needs its own check.

## Mean using the article

Write T for testosterone in µg/L, L for LH in IU/L, X = TL, N = 29 and n = 28. The index in the publication’s units is aX. Pad the vector of L with one zero opposite the unmatched T. Center each length-N vector at its own mean. The squared length of the centered L vector is (n−d) sL² + n(N−n) mean(L)²/N, where d = 1 for sample SD or 0 for population SD. Apply Cauchy–Schwarz to the centered dot product. This gives

```
|mean(X) − mean(T) mean(L)| ≤
sT sqrt{(N−d) [(n−d) sL² + n(N−n) mean(L)²/N]} / n .
```

The radius increases with the SDs. Even the lower endpoint increases with mean L here. [product.csv](results/product.csv) includes rounding and alternate conditional denominators. Using divisor n conservatively covers mixed SD conventions too. For the all-below scenario, mean(X) ≤39.81. The mean paired T must exceed (29×5.585−10.55)/28 and the paired population SD is at most 2.075√(29/28). Subtract the minimum product of means from 39.81 and divide by the maximum product of SDs to obtain a conservative negative correlation bound. [covariance.csv](results/covariance.csv) also shows the implied Italian covariance interval in SI units.

## A separate test that ignores the printed index mean

Use the thesis component ranges widened to T in [2.405,10.55] and L in [2.585,14.65]. Write t = T−5.59 and l = L−7.91. If aX ≤138 then TL ≤39.81. On this domain,

```
(TL−38.3)² ≤ −65 − 126t + 10.6t² − 89l + 5.7l² .
```

The unmatched T contributes the nonnegative quantity 365 − 126t + 10.6t². The coefficients came from exploratory numerical optimization of an upper bound followed by conservative rounding. The check uses exact rational arithmetic over the full intervals, independent of the search. For fixed T the difference between the right and left sides is concave in L since 5.7 − T² < 0. It suffices to check L = 2.585, L = 14.65 where allowed and L = 39.81/T elsewhere at the upper boundary. Multiply the last polynomial difference by positive T². The script verifies strictly positive Bernstein coefficients over each of 64 subintervals per edge, including the unmatched bound. Bernstein basis functions are nonnegative and sum to one. [certificate.csv](results/certificate.csv) records the minimum coefficient on each edge.

After summing over 28 pairs, the left side dominates the centered sum of squares of X. Use the component means and SDs to bound the total right side including the unmatched term.

```
−65×28 + 365 + 126×29×.005 + 89×28×.005
  + 10.6×29×(2.075²+.005²) + 5.7×28×(3.025²+.005²)
  = 1359.73055 .
```

Thus SD(aX) ≤3.47√(1359.73055/27). See [spread.csv](results/spread.csv). This second check relies on the same component summaries, so it is a distinct constraint on the ASI row within one study.

## Conditional count extremes

Treat 44.6 and 25.9 as the mass-product mean and SD. Two alternative supports for X suffice. The first is [0,138] if 0/28 came from comparing the unconverted product with 138. The second is [2.405×2.585,10.55×14.65] if only the thesis component ranges are assumed. Write [m,h] for either support and c = 138/3.47.

- If at most one index reaches 138 after conversion, the total of X is ≤h+27×39.81, below 28×44.55.
- If at least 27 reach 138, at least 27 X values are ≥c. At fixed sum the sum of squares is maximized by transferring mass to the largest eligible term first. Use the largest possible total 28×44.65. The maximizing multiset has one term at m, 25 at c, one at h and the remaining term between c and h. Subtract only 28×44.55² and divide by 27. The resulting upper SD is below 25.85 for either support.

[conditional_bounds.csv](results/conditional_bounds.csv) gives the two arguments. [feasibility.csv](results/feasibility.csv) shows separately constructed numerical examples attaining both extremes under both SD conventions. Each respects the article’s rounded T, L, X means and SDs, T and L high counts, the four thesis component extrema and every X below 138. The construction uses bounded optimization and direct constraint checks at eight-decimal precision. Its high sets and pairings are freely chosen mathematical examples. There is no observed pairing information in the code. The only outputs are aggregate checks. Floating-point optimizers can yield different examples. Failure to find an example would not prove exclusion. These bounds concern the enumerated constraints, without additional subgroup assumptions. When the two X moments are dropped, separate examples attain zero high while preserving the component margins.

## SHBG and the broader ECG grouping

[shbg.csv](results/shbg.csv) uses the one-sided variance inequality for the empirical distribution. At least a fraction (μ−c)²/[s²+(μ−c)²] exceeds c = 15.2 when μ ≥60.25 and s ≤21.15. [shbg_alternative.csv](results/shbg_alternative.csv) checks an alternative cutoff of 76.70 while retaining 8/29 above. After removing the thesis minimum and maximum, solve the remaining two moment equations for two masses with weights 20 and 7 and verify support and threshold membership.

[ecg.csv](results/ecg.csv) uses only the Table 11 split and the reported total T SD. For group sizes u and v and difference D, the point-biserial correlation is D√[uv/(N(N−d))]/sT. Within-group residual sum of squares equals (N−d)sT² − uvD²/N. Its contribution to the squared Welch standard error is minimized by concentrating it in the larger group, giving a conservative bound. This grouping comes from the dissertation. The journal’s Table 3 separately reports 20/30 with a composite repolarization finding and 21/30 with any pathological ECG. Do not equate the categories on the basis of similar counts.

## Checks on provenance and alternatives

The publisher page, Crossref metadata and PubMed links for PMID 35132468 did not reveal a correction on 18 December 2026. Targeted PubMed searches for Ulm and SBMA and for androgen sensitivity and SBMA identified the 2018 German study, 2022 paper and 2026 related reports. OpenAlex and DataCite returned the dissertation on German-language searches including “spinobulbäre Muskelatrophie” and “Ulm Steinmetz”. No explicit crosswalk from the 2018 group was located. Its publisher page provided the abstract. [Michels et al. 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13842239/) Methods reference ethics 222/15 and 258/22. The German cohort has 67 participants and could overlap the 2022 series. These searches are targeted and cannot exclude a later correction or other sources.

One reason to qualify cross-version matching is the troponin label. The thesis Table 5 on p. 21 reports troponin I at mean 40.16 ng/L in 25, with prose “21 (88 %)” and p. 37 mentioning troponin T in 23/25. The journal reports T at the same mean and n, with 22/25 = 88%. The later Michels laboratory methods associate a 14 ng/L threshold with T and 35 ng/L with I, and its Table 1 lists I as unavailable for Germany. This supports a possible labeling correction between versions. It cannot identify the earlier assay with certainty. Do not count the two versions as independent evidence for two analytes.
