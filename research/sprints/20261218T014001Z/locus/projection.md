# The local prediction worked. A distant peak challenged it.

AI-assisted, preliminary · 18 December 2026 UTC · [Assay comparison](README.md) · [First nine markers](linkage.md) · [Sources](methods.md)

**Research use.** A single EDA2R coding association projected through reference linkage predicts much of the Olink pattern across AR. The proximity of an association to the repeat is therefore weak evidence that the repeat changes EDA2R. For a second, distant peak, ask for the actual within-study genotype correlation or a joint regression before interpreting two mechanisms.

![Olink and SomaScan effect estimates compared with a projection from EDA2R rs1385699. Local Olink estimates approach the projected values and a distant X peak is much larger.](projection.svg)

## L06f | Coverage correction, 13:08 UTC

During the [kidney follow-up](kidneyX/) we found that a narrow byte range could end before the target even when a tabix entry referred to that range. We therefore repeated the full calculation with wider reads, requiring the **observed complete coordinates** to bracket every requested interval. The initial 291 distant matches and 290 scored (290 correct signs, median error .1625, 37.29% squared error reduction) became 309 matched and 308 scored, including 18 additional positions in the 56 and 57 Mb bins. The tables and sensitivity checks below now use the expanded extraction. The local AR and EDA2R results, the plot and the failed magnitude criterion were unchanged.

**Correction impact 3/10.** High confidence in revised coverage. The study and panel assumptions still limit interpretation. Use [wider.py](wider.py) for future checks.

## L06e | The AR region

**12:17 hypothesis, 12:26 scoring rule, 12:28 results.** After inspecting the summary scan, selected extremes and the [first linkage calculations](linkage.md), we tested how well the rest of the region follows a one-variant model. This was a forward check on a selected window, with the same people and correlated genetic markers throughout. It cannot establish the causal variant.

For each marker, predict its coefficient as the Olink estimate for rs1385699 T (−.33027) times the slope of that allele on the marker. Use no fitted scaling. Get the slope from an **external** panel (1000 Genomes phase 3), centered separately in each of 26 source populations. Weight broad groups by the composition of the MESA genetic analysis. Compare with the observed marginal coefficients in [MESA](https://doi.org/10.5281/zenodo.17642645). We expected over 75% correct signs, median absolute coefficient error below .08 and more than 50% reduction in squared error versus predicting zero in the common, strong AR subset.

| Olink comparison | Same direction | Median absolute error | Squared error reduction |
|---|---:|---:|---:|
| Strong in the covered AR interval | 18/18 | .045 | 91.0% |
| All eligible in AR | 52/52 | .079 | 74.2% |
| Strong in entire cis interval | 1,732/1,732 | .048 | 82.0% |
| All eligible cis | 2,275/2,323 | .052 | 78.4% |
| Cis outside central 500 kb | 1,460/1,506 | .052 | 80.6% |
| Eligible published distant X hits | 308/308 | .163 | 37.6% |

Strong means Olink P<5 × 10⁻⁸. These are overlapping subsets. **91% concerns squared error in a set of coefficients. It says nothing about the fraction of variation explained in people.** The raw Olink coefficient scale matters. Using the same Olink projection for SomaScan gives just 584 of 2,323 directions and 16.2 times the error of predicting zero. Small opposite-direction effects are common on that platform. Correlation, measurement noise, selection and normalization require a paired check.

Across strong AR markers the male-only reference gave 18 of 18 signs and 92.9% error reduction. Rebuilding reference genotypes by person with males coded 0/1 or 0/2 yielded 90.3% or 91.7%. These are sensitivity checks with overlapping people.

**Impact 5/10.** High confidence in the arithmetic. Moderate confidence that linkage supplies a plausible explanation for the AR pattern. A different correlated allele or underlying ancestry effect could work as well. Ask for conditional effects before treating AR as an independent protein locus. Potential 7/10 if a case–control contrast changes materially within genotype or founder strata.

## L07 | What the single-variant model misses

The more difficult forecast used the same targets on the selected distant X hits. Direction held up. **Magnitude failed** both criteria. At rs3021315 C, the previously seen peak at X:54404242, the prediction is +.107 against +.348 observed. The Olink trans fine-mapping result gives it PIP .962 ([Nicholas et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12847899/) ST10 row 1789). This probability is local to the fine-mapped region, with bounds 53,904,242–54,904,242. It cannot exclude a tagged variant near 66.6 Mb.

A seemingly persuasive alternative is to **pool** all reference chromosomes, leaving group means in the calculation. That predicts the trans coefficients with 96.7% error reduction, median absolute error .040. It also predicts the eligible cis coefficients with 91.4% error reduction. Restricting instead to the EUR reference gives only 20.7% improvement for trans, despite 95.1% for strong AR markers. Reference choice matters most where the model is least secure.

### L07b | How much residual linkage would it take?

**12:31 forecast, 12:32 check.** We expected a residual point estimate under centering but insufficient evidence for independence. Orient both genotypes to genomic C. Under matched ordinary linear regressions, their partial correlations with the protein are approximately .281 and .208. To drive the distant point estimate to zero after conditioning on rs1385699 alone requires residual genotype correlation .742. Much smaller correlations suffice to lose conventional thresholds.

| Target in a hypothetical conditional test | Lower positive genotype correlation required |
|---|---:|
| P ≥ 10⁻¹¹ | .218 |
| P ≥ 5 × 10⁻⁸ | .336 |
| P ≥ .05 | .620 |

We can bound linkage under stronger assumptions. Take the four published group frequencies at face value. Assume common sex-specific frequencies within each group, random pairing of female haplotypes, the same ploidy weighting across groups and adjustment by group alone. For C frequencies p at the coding marker and q at the distant marker, the joint haplotype frequency cannot exceed min(p,q). Summing n × [min(p,q) − pq] over groups gives a maximum covariance numerator. Divide by the weighted q(1−q) sum to bound the projected slope. This gives **.813** in the classified 1,852. Even adding a separate group of 37 with maximal variance and slope one gives at most .826. Thus the point projection reaches at most +.273 under this model. The observed coefficient is +.348. The maximum correlation in the classified calculation is .600.

This is **a constraint on a model**, with rounding and sampling uncertainty. The difference is small relative to selection, uncertain covariance and transport. Centering on population labels differs from residualizing with genotype PCs, and local ancestry can persist over large segments of X. Other common and rare signals, including the several UKB signals, may contribute. Several hypothetical conditional P values are computed in the code solely to calibrate sensitivity. There is no independent conditional discovery here.

**L07 and L07b impact 4/10.** Moderate confidence in the transport failure, low in a distinct biology. A joint coefficient with its covariance, ideally in unrelated men with complete covariates, would distinguish explanations.

## L08 | A separate check from the standard errors

**12:28 forecast, 12:29–30 check.** If the same residual outcome is used for every marker in ordinary regression, its residual sum of squares before adding a genotype equals

```
SS(outcome) = SS(genotype) × (β² + residual_df × SE²)
```

Thus 1/(β² + df × SE²) tracks the **relative residual genotype variance** even when the genotypes are unavailable. The published t and P pairs imply about 1,859 degrees of freedom. We expected the shapes from the two assays to agree and a centered reference to predict the shapes better.

* Over all 4,869 local variants the two independently calculated variance profiles correlate **.999991**. Their ratio has median 1.565 and 1st–99th percentiles 1.555–1.591. The assays share genotypes.
* Among 2,356 common local variants (including named variants here), the Olink profile correlates .958 with the panel-centered model, .861 with raw MESA f(1−f) and .818 with the uncentered global reference. For the 308 eligible distant markers, the corresponding figures are .919, .123 and −.070. Ranges are narrow in this selected set. On the local set, median absolute log deviation after allowing one scale factor is .097, .208 and .199. In the quarter showing greatest between-group differentiation, it is .017 versus .033 for the raw MESA model, with scale fitted within that quarter.
* A further check assumes ideal unit-variance inverse-normal outcomes, approximately equal sexes, equilibrium within groups and male dosage doubled. Raw 3f(1−f) in place of residual genotype variance would imply residual SomaScan variance above one for 1,491 of 2,356 local markers. The centered reference gives zero such violations. These assumptions are deliberately restrictive. The ratio and shape checks are more robust than the absolute scale.

**Impact 5/10.** Centering matters for compatibility with the reported errors. The success of pooled linkage at predicting the trans coefficients does not show the investigators omitted ancestry adjustment. This diagnostic addresses the **diagonals** of a genotype covariance matrix. It cannot recover the cross-products needed for the conditional test. Different missingness, covariates, normalization, robust errors or mixed models could defeat the identity.

## Reproduce

First follow the [MESA summary extraction](methods.md). The scripts read [UCSC hg38-to-hg19 chain data](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz) locally and check the SHA-256. Only the main forward X chain is used. Each site must then match the open 1000 Genomes GRCh37 phase 3 reference on position, both forward alleles, complete calls and expected ploidy. The original two calculations used separate passes. The revised script shares a range-checked retrieval between the two moment implementations. No reference participant records leave memory.

```sh
python -B wider.py qcache mesa.xlsx lift.gz > project.log
# To reproduce the original shorter extraction only
# python -B project.py qcache mesa.xlsx lift.gz > first.log
# python -B variance.py qcache mesa.xlsx lift.gz > first_variance.log
python -B taglimit.py qcache mesa.xlsx
python -B diagram.py qcache project.log projection.svg
```

* Of 4,869 local rows, 4,645 single-base substitutions map and 4,534 match the reference. Of 346 thresholded distant rows, 330 are single-base, 328 map and 309 match. All matches have at least ten copies of each allele across the reference. Main scoring requires minor allele frequency at least .05 in MESA and .02 in the reweighted reference. The covariate model uses AFR/AMR/EAS/EUR weights 433/220/267/932. No reference group is assigned to the 37 unclassified people.
* Named and displayed diagnostic markers and all ST5 rows 8629–49 are excluded from main scoring, using the explicit position list in [project.py](project.py). These “other” markers remain correlated with the inspected results. Global sensitivity uses all five broad groupings, including SAS. Alternative scores omit markers without variation under the chosen reference. The tests and visualizations all reuse the same summary studies.
* Squared error reduction = 1 − Σ(observed−predicted)²/Σ(observed)². [variance.py](variance.py) recomputes moments via subgroup sums and rebuilds reference dosage alternatives. [taglimit.py](taglimit.py) uses the centered model values printed by that script, ST1 row 4, ST5 row 8631 and ST10 row 1789. Conditional correlation with the distant marker is (b−ar)/√[(1−a²)(1−r²)] where a and b are the two genotype–outcome correlations and r the hypothetical genotype correlation. Use 1,858 df after adding one predictor. The plot uses marginal coefficients with ±1.96 SE. No interval was estimated for transfer of linkage.
