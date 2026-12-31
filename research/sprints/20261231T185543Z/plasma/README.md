# Why some SBMA plasma markers disagree across sites

**Research decision.** Retain promising markers and collect two kinds of evidence alongside them. Record red-cell damage in each tube and the blood-cell counts from the same draw. Either measurement alone could leave an important source of variation unexplained. These results cannot determine whether anyone’s samples were mishandled.

[Tebbenkamp et al.](https://doi.org/10.1172/jci.insight.176383) measured plasma proteins at NIH and UCL. For each protein, I subtracted the UCL estimate of SBMA minus control from the NIH estimate of SBMA minus control. A large positive gap means that the estimated SBMA association was more positive at NIH. That can happen even if both sites saw an increase. This comparison uses the same small clinical cohorts throughout.

## A clue from an unrelated human study

[Davies et al.](https://doi.org/10.1016/j.ebiom.2023.104686) published a list of proteins associated with a 0–4 hemolysis score in the Liverpool Lung Project. The list covers newer Olink panels missing from the earlier [controlled experiment](https://doi.org/10.1021/acs.jproteome.5c00069). The original SBMA paper did not provide a hemolysis score for each subject in the effect table.

| Among newer assays | Higher in SBMA at NIH and lower at UCL | Median gap in log₂ units |
|---|---:|---:|
| On the Liverpool list | 282 of 370 (76%) | 0.788 |
| Outside the list | 128 of 420 (30%) | 0.184 |
| On the list, excluding joint hits | 278 of 361 (77%) | 0.789 |
| Outside the list, excluding joint hits | 128 of 398 (32%) | 0.184 |

A missing coefficient has unknown size. The 370 listed assays show a **rank correlation of 0.478** between the signed hemolysis coefficient and the gap, ranging from 0.367 to 0.625 in the four newer panels. Removing the jointly selected markers gives 0.467. The units here are assays. They share pathways, measurement effects and the same participants. The size of this table gives no basis for a 370-person precision claim.

The effect is asymmetric. Across both panel generations, only 29 of 61 proteins with a negative hemolysis coefficient had a negative gap, with rank correlation 0.076 within that subset. The 749 positive coefficients showed a correlation of 0.462. A simple model in which differential hemolysis explains the entire pattern fails this check.

## Why the choice of measurements matters

[UK Biobank](https://doi.org/10.1038/s41586-023-06592-6) estimates how much additional variation in each protein was associated with blood measures. This score tracked the gap more closely than the Liverpool coefficient in the 370 newer assays (rank correlation 0.639 versus 0.478). Its relationship to the two sites was uneven (NIH 0.094, UCL −0.676). Both the gap and the site-specific directions matter.

- **Matched pairs.** Among newer assays outside the 46 joint hits, I matched proteins on panel and hemolysis rank. The protein with the stronger blood association had a larger gap in **57 of 64** pairs. Reversing the comparison and matching on the blood association, the protein with the larger hemolysis coefficient had a larger gap in **46 of 66** pairs. Matching on precision too gave 39 of 45 and 24 of 40. These descriptive comparisons use different pairs.
- **Held-out panels.** Fitting relationships on three newer panels and predicting the gap on the fourth gave mean absolute errors of 0.482 for a constant prediction, 0.412 for hemolysis, 0.375 for the blood score and 0.359 for both. Adding hemolysis to blood measures improved error by 4.4% across the listed assays. All four panels improved. With additional technical and biological predictors, only two improved. For all 790 newer assays, knowing list membership improved 0.363 to 0.358. The scores have limited additional predictive value once other information is known. These predictions concern protein estimates, with no holdout of patients or clinical sites.
- **Specificity.** An independent 18-hour processing-delay measure tracked the gap about as closely as the Liverpool score on the same 180 assays (0.651 and 0.649). On 691 matched proteins, another technology, SomaScan, gave a hemolysis correlation of −0.166 with the Olink gap, versus 0.570 for the Liverpool Olink score. The data cannot separate processing delay, blood composition or release, biological effects, and assay-specific behavior.

## A practical short list

Of 46 assays passing each site’s published adjusted P < 0.05 and detection above 50% at both sites, all six with opposite directions appeared on the Liverpool list. The controlled Olink study covered HGS and NUDT5. The four additional targets are **HHEX, OTUD7B, SSNA1 and UFD1**. Five of the six are also linked to the two platelet-associated variant lists tested earlier.

Seven of the other 40 also appear on the list. These are **CA3, DTNB, GOT1, HSPA2, NGRN, THOP1 and USP28**. CA3 is illustrative. Its estimated log₂ contrast is +2.68 at NIH and +2.60 at UCL. Uniform exclusion on the basis of the external list would remove this close agreement. Consistency alone also cannot establish disease specificity, prognostic value or responsiveness to therapy.

**The smallest discriminating check.** Ask whether within-site case and control distributions of a hemolysis index or free hemoglobin, complete blood count including platelets, collection-to-spin time, and processing batch differ. Review the distributions blind to candidate outcomes, then check whether the six estimates converge among comparable specimens. Show original estimates alongside any adjusted or restricted analysis, distinguish repeat draws, and retain stage and clinical covariates. A genuine effect of SBMA on blood biology could be removed by adjustment. If records are absent, a prospectively balanced collection is more informative than subtracting an external score. The same questions apply to [the plasma lipid study](../lipid/context.md), which used different people and a different assay.

## How to audit this result

[Methods, caveats and reproduction](methods.md) · [All 46 selected proteins](results/joint_hits.csv) · [Membership counts](results/membership.csv) · [Matched pairs](results/pair_names.csv) · [Panel predictions](results/prediction.csv) · [Alternative exposures](results/alternatives.csv)

The [initial comparison](plan.md) reproduced a [previous result](../../20261218T014001Z/assay/handling/README.md). The added evidence is the Liverpool comparison, extension to newer proteins and tests of what that measurement adds. The [decision record](recheck.md) distinguishes what was already known when these checks were designed. No new SBMA cohort was studied.
