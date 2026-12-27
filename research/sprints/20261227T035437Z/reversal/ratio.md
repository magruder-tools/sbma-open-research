# A difference that survives every weighting of the two pump RNAs

**27 December 2026 UTC · Exploratory secondary analysis in mice.** [What prompted the comparison](README.md) · [Source study](https://insight.jci.org/articles/view/203215) · [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395)

**In these 12 bulk muscle libraries, every treated mutant has more than 8.99 times the wild-type Sln signal relative to either pump RNA, compared with every wild-type mouse.** The same bound holds for any fixed, nonnegative weighted sum of the two pump RNAs, with some positive weight. This is an exact property of the deposited expected counts. It is neither a confidence limit for a population nor a measure of calcium transport.

The result rules out one simple explanation for the high ratio in this sample. Switching from Atp2a1 (SERCA1) to Atp2a2 (SERCA2), or changing their weights, cannot make the treated samples look typical of the wild-type group. Other explanations include a particular fiber subtype or other cell population rich in Sln, altered transcription per cell, RNA processing and an assay artifact affecting the three transcripts differently. A mixture of two pump RNAs is a narrow model of composition.

## What actually changed?

Log₂ counts averaged over four male mice per group, without adding a constant. Ratios are calculated in each library before taking group differences. The second column compares untreated AR113Q with wild type. The third compares treated AR113Q with untreated AR113Q, and the fourth gives the resulting fold relative to wild type on the original scale.

| Within-library ratio | Disease gap | ASO shift | Treated / wild type | Range omitting one mouse per group |
|---|---:|---:|---:|---:|
| Sln / Atp2a1 | +6.09 | −1.56 | **23.11×** | 20.78–28.35× |
| Sln / Atp2a2 | +3.86 | −0.06 | **13.87×** | 12.14–16.02× |
| Sln / Actn3 | +6.61 | −1.87 | 26.68× | 22.81–33.73× |
| Atp2a1 / Actn3 | +0.52 | −0.31 | 1.15× | 1.08–1.19× |
| Sln / Pln | +4.62 | −0.97 | 12.50× | 10.47–14.70× |

**The residual and the response are different questions.** Sln remains high relative to either pump. Its apparent decline with treatment is far larger relative to Atp2a1 than Atp2a2. A large residual does not mean no response. Within-library log ratios cancel sample-wide scaling. They cannot determine absolute molecule counts, pathway activity or restoration of function.

## A bound without selecting a preferred denominator

For one treated mouse i and one wild-type mouse j, let S denote Sln and P₁ and P₂ the two pump signals. Use the common divisor aP₁ + bP₂ with a,b ≥ 0 and a+b > 0. The treated-to-wild ratio of ratios is

```
(Sᵢ / Sⱼ) × (aP₁ⱼ + bP₂ⱼ) / (aP₁ᵢ + bP₂ᵢ).
```

This is a weighted average of the two individual ratio folds, with weights proportional to aP₁ᵢ and bP₂ᵢ. The smaller pure-pump ratio is a lower bound. Take the minimum over all 4 × 4 comparisons. The two pure-pump minima are 12.5125 and 8.9937. Thus **8.9937×** is the approximate sharp minimum before rounding. All possible weights for the same sample pair are covered. The 16 contrasts reuse eight mice. The analogous minimum for untreated mutant versus wild type is 7.6462. Comparing treated versus untreated mutants gives a much wider range relative to unity, 0.171–1.916.

For perspective, if every individual input lay between 1/f and f times its recorded value, the worst treated-to-wild ratio could fall by a factor of f⁴. At f = 1.5 the worst bound remains 1.77×. At f ≈ 1.732 it reaches one. This is a sensitivity calculation, with no error distribution assumed. Only 20–27 expected Sln counts appear per wild-type library. Extra technical error in small counts and biological heterogeneity remain live issues.

## Recheck the individual genes

With median-ratio scaling the treated means are 0.815× wild type for Atp2a1 and 18.84× for Sln, using geometric means. Under counts per million they are 1.096× and 25.33×. The sign of the small Atp2a1 residual depends on scale. Across all 64 choices omitting one mouse per group, with factors refitted, the fraction of absolute log gap closed ranges from 57% to 86% for Atp2a1 and 9% to 20% for Sln across the two methods, rounded outwards. These are sensitivity ranges, not statistical intervals.

For the original Eda2r question, a one-sided pointwise Welch lower limit for T + 0.5D is positive under both approaches, +0.413 and +0.471 respectively. These are alternative models on the same mice. The genome-scale selection caveat in the [workbook analysis](README.md) applies.

## How to check

1. Download [expected counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/suppl/GSE305395_07587-ZY_gene_expected_count.csv.gz) and [GEO metadata](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305395/soft/GSE305395_family.soft.gz) to one local directory. Use Python with pandas, SciPy and NumPy.
2. Run `python counts.py DIRECTORY` followed by `python cone.py DIRECTORY`. [counts.py](counts.py) uses GEO titles and library names for the 52-week cohort. It verifies every ratio under both scalings and uses independent group means, group variances and Satterthwaite degrees of freedom. [cone.py](cone.py) checks the algebra and pure-pump extrema, then verifies mixed weights numerically.
3. [All estimates and deletion ranges](results/mice.csv) · [Pairwise extrema](results/every_pair.csv). Columns half_L and half_U are separate one-sided 95% limits for T + 0.5D. The sign needed for a particular inference depends on the original direction. No individual patient material is used.

**Next check.** Look for expression within the same nuclear classes and in reference denervation datasets. A high ratio in a rare fiber type could produce a high bulk ratio without an increase within a single fiber. Test this before making a mechanistic claim.
