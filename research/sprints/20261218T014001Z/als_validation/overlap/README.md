# P55a–c · Would an ALS score also pick up SBMA?

AI-assisted, preliminary · 18 December 2026 UTC · [ALS model comparison](../) · [Results in individual proteins](../../als_effects/) · [How the rank bound works](bound.md)

**Use SBMA among the difficult controls in ALS biomarker work.** Ten of the 17 proteins in a published ALS panel also appear on an SBMA list of 40. A simple signed average rises in both diseases. Even allowing the most unfavorable correlation structure, the NIH summary numbers imply at least **180 correctly ordered SBMA–control pairs out of 225** under a specific two-sample interpretation. The score was selected with knowledge of both conditions. This is a constraint on the original sample. It gives no performance guarantee elsewhere.

Neurofilament light (NEFL) behaves differently. Its shift exceeds every one of the ten signed shifts in the ALS comparisons and falls below every one in the two SBMA studies, using the scaling here. A direct comparison is needed to know if any of the ten adds useful information to NEFL when the controls include genetically confirmed SBMA.

## P55a · A group contrast one can compute from summaries

**Forecast 14:15 and 14:58, result 15:05.** We already knew the individual results and predicted both the common rise and the relative reversal. From the ALS Training controls regress each protein on age, sex and tube, and use the residual SD as a unit. Sign by ALS discovery, with ART3 decreasing and the other nine increasing. Average ACTN2, −ART3, CA3, CSRP3, DUSP29, EDA2R, HSPB6, MEGF10, MYOM3 and NEB after scaling. Subtract that average from NEFL on its own standardized scale. All differences below are case minus the named study's controls. The magnitudes measure change in individual protein SD units. The SD of the average itself need not equal one.

| Group | Common ten | NEFL | NEFL minus ten |
|---|---:|---:|---:|
| SBMA, NIH 15/15 | +2.620 | −0.313 | −2.933 |
| SBMA, UCL 19/12, repeated measurements | +2.850 | −0.516 | −3.366 |
| ALS, Testing 48/74 | +0.940 | +3.229 | +2.289 |
| ALS, Extra 14/32 | +1.183 | +3.431 | +2.248 |
| ALS, both sets 62/106 | +0.990 | +3.324 | +2.334 |
| ALS, EDTA cases vs neurological controls 15/49 | +0.953 | +2.857 | +1.903 |

ALS estimates adjust for age, sex and tube where variable. Against neurological controls the approximate HC3 interval is +0.397 to +1.510 for the ten and +0.920 to +2.887 for the difference. The last two rows reuse participants. UCL here is a weighted sum of fitted coefficients. Repeated models may weight people differently. Neither SBMA group directly contributes an ALS comparison. Scale transfer, matrix and assay differences, age, disease stage, kidney function and ascertainment are all live alternatives. Holding the ALS Training control adjustment fixed, pooled ALS AUCs are .945 NEFL, .838 common ten and .882 difference. Subtraction sacrifices performance in this particular comparison.

## P55b · Which conclusions need no covariance estimate?

**Method tested 15:02, result 15:05.** For NIH only, suppose the reported rows represent ordinary unadjusted contrasts on the same 15 cases and 15 controls with the standard pooled errors. [P05](../../protein-age/) gives evidence for this reading and a reason to verify it with the authors' formula. The paper describes an age adjustment. All reported NIH protein tests match 28 residual degrees of freedom. A model with an intercept, case indicator and age would ordinarily have 27.

| Score | Absolute shift / upper SE | Minimum absolute pooled standardized difference | Minimum fraction of strictly ordered cross-group pairs |
|---|---:|---:|---:|
| Signed average | 6.619 | 2.417 | 180/225 |
| Same, worst single omission | ≥6.43 | 2.348 | 177/225 |
| Same, only five ≥90% above detection at both sites | 7.297 | 2.665 | 180/225 |
| NEFL minus average, lower in SBMA | 4.194 | 1.531 | 134/225 |
| Signed average of other six excluding NEFL | 1.284 | 0.469 | 29/225 |

Rounded to displayed precision. The bound for the ten is .800 versus .758 by the simpler one-sided variance inequality. The ten's shift could move by at most .174 standardized units under the [P05 common linear age adjustment](../../protein-age/), the difference by .307. We do not apply the order bounds to hypothetical age-adjusted measurements. Tied cross-group pairs count against the bound. A low floor says little about the actual ordering.

## P55c · Positive weights and incremental value

**Forecast 15:05, results 15:06–07.** Pooling, separating by split, sex, source and control type gives nine overlapping ALS comparisons. With crude, age/sex/tube and age/sex/plate models there are 270 component estimates. All exceed zero (smallest +.098) and all fall below the corresponding NEFL estimate (minimum gap .357). Thus every nonnegative weighted average of the ten preserves the relative direction at the observed estimates. In the age/sex/tube models the smallest NEFL-to-largest-component ratio is 1.3248. In the SBMA fits the narrowest gaps in the other direction are 1.583 and 1.804. Only the average and related fixed scores were checked on alternative scales. For these, scaling by healthy controls or using raw NPX preserves the relative sign. The primary average and difference survive one ALS participant deletion at a time. There is no simultaneous confidence guarantee for these signs.

Any nonzero positive combination of the nine signed measures other than MEGF10 has an NIH floor of at least 165/225 under P55b. The worst case over all ten is only 105/225. These follow from the weakest individual ratio of absolute shift to SE among the eligible proteins. The removal of MEGF10 is prompted by that same calculation.

**Do they help a model?** Predicted at 15:06 that gains would be uncertain. Add one protein, the average or all ten to the same logistic model with NEFL, age, sex and tube. The largest single Testing gain is ART3 (+.0084). Adding all ten increases AUC by .0107 in Testing (baseline .9592), .0558 in Extra (baseline .9442), .0219 pooled, .0072 in men and .0395 against neurological controls. All 60 approximate paired intervals include zero before adjustment for the 12 additions. The joint fit perfectly orders the small Extra set. That makes nominal variance estimates particularly fragile. No conclusion of equivalence follows. The estimates leave room for a meaningful gain against clinically similar controls.

**Judgment.** P55a/b 6/10 for selecting disease controls and extracting conditional limits from public data. P55c 5/10 for benchmark choice. High confidence in the arithmetic and moderate in the assumed NIH model. Low confidence that the calibration transfers. Potential 7/10 if a new, harmonized lower motor neuron cohort confirms substantial false positives or a clinically useful improvement over NEFL with the same covariates at fixed specificity. The earlier [direct study, Fig. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6511101/) already supports a blood neurofilament difference. The opportunity here is to test the consequences of adding shared proteins.

[Data, proof and rerun instructions](bound.md). The scripts recreate the detailed aggregate tables locally.

[Follow-up using fitted ALS models and ALS-only marker selection](transfer.md)
