# How many unusual samples could erase the NIH EDA2R difference?

**L04 and L04b · 18 December 2026 UTC · Preliminary, AI-assisted.** Neither a single control nor a handful of unusual results can account for the NIH group mean difference by selective removal, conditional on the two-group model. A large inherited or assay effect shared by many people could still matter. Test those possibilities in a replication that includes common genetic backgrounds and another assay.

## Result

The NIH discovery comparison included 15 men with SBMA and 15 controls. The published EDA2R difference was +1.20992 on the reported log₂ scale. Even removing the **five most influential observations** cannot reduce the difference below +0.65876. Ten deletions still leave at least +0.10760. Eleven in one arm is the first point at which the summary information alone permits a zero difference. With the same number removed from each arm the sign is guaranteed through eight per arm, and can fail at nine per arm.

| Total removed, from either arm | Minimum EDA2R difference | Smallest absolute t | Largest nominal P | Upper bound on BH value | Of 40, direction retained | Of 40, BH below .05 guaranteed |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1.210 | 5.808 | .0000031 | .000257 | 40 | 40 |
| 1 | 1.002 | 5.520 | .0000076 | .000631 | 40 | 38 |
| 3 | 0.820 | 4.898 | .000049 | .00406 | 40 | 34 |
| 5 | 0.659 | 4.191 | .000350 | .0293 | 40 | 32 |
| 6 | 0.573 | 3.792 | .00101 | .0837 | 40 | 26 |
| 9 | 0.255 | 2.222 | .0387 | 1 | 34 | 0 |
| 10 | 0.108 | 1.358 | .192 | 1 | 32 | 0 |
| 11 | −0.083 | 0 | 1 | 1 | 24 | 0 |

Differences and t values rounded to nearest, probability bounds rounded up. [Full precision](results/limits.csv) · [40-marker table](results/panel.csv) · [Unequal removals](results/splits.csv). The sign and t minima are separate worst cases. The same underlying arrangement need not attain both.

After five removals, the minimum absolute difference in the original direction is also large for ART3 (1.000) and RGMA (0.550), both lower in cases. Their adjusted P upper bounds are 0.00125 and 0.0251, respectively. For MEGF10 and NDUFS6 the BH guarantee already lapses after one. Failure to guarantee significance cannot establish that any actual deletion would erase a finding.

## Why this matters for genetic controls

[UK Biobank Supplementary Table 9](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx), rows 4650–51, reports low-frequency X variants associated with measured EDA2R. A few carriers with unusually low signals in controls could in principle inflate the NIH contrast. The extent to which **discarding** a small number of such specimens can attenuate the observed difference is tightly limited. The result also covers other extreme observations. No genetic data from NIH participants were used. It does not bound changing readings to different counterfactual values or standardizing the entire cohort to another ancestry. A shared calibration shift, common linked haplotype, systematically different age, disease-related kidney function, or muscle state could act on many measurements. The separate age sensitivity in [P05](../protein-age/) does not simultaneously model deletions.

**Current impact 5/10.** High confidence in the mathematical result, conditional confidence that it applies to the study. The NIH t/P pairs for all 2,925 proteins fit 28 degrees of freedom, but the article describes age adjustment. An analyst can deprioritize an explanation relying only on a few exceptional observations under the stated two-group model. A verified different weighting or regression model would require redoing the bound. Potential 6/10 if an orthogonal assay and genotype-stratified samples separate a common background effect from disease. The within-case creatinine discrepancy concerns a different estimand.

## Proof and checks

Let n=15 per group, d=2(n−1)=28, D be the fitted difference oriented to be positive and s its original standard error. With equal-variance ordinary least squares, the total within-group residual sum of squares is S = d n s²/2. Let i and j observations be removed from the respective groups. In each group the weight of a retained observation in its mean changes from 1/n to 1/(n−i), and that of a removed observation falls to zero. The vector of weight differences is centered in each group. Its squared length in that arm is i/[n(n−i)]. Thus Cauchy–Schwarz gives the exact continuous minimum D − A s, where

    A² = (n−1) × [i/(n−i) + j/(n−j)].

This least favorable orientation uses all variation along one direction. To minimize the t statistic, some variability must remain. Write x for the fraction of the *residual norm* aligned with that adverse direction. The squared norm used by that projection is x² S. Vectors centered within the retained groups are orthogonal to this direction, so their squared norm is at most S(1−x²). That upper bound is attainable by putting all remaining variation in those centered vectors. The re-estimated variance of the group difference is then at most B s²(1−x²), with

    B = d/(d−i−j) × (n/2) × [1/(n−i) + 1/(n−j)].

Minimize (D/s − A x)/√[B(1−x²)]. For t=D/s>A the optimum is x=A/t. Otherwise the absolute t can reach zero or approach it at the boundary. The infimum of absolute t is therefore √[max(t²−A²,0)/B]. This requires at least one residual degree of freedom. Discrete measurement grids, score bounds, ties or a specified covariate distribution may make the continuous worst case unattainable.

For a fixed total from one to fourteen, both A² and B are maximized when all deletions are in one group by convexity. The code checks every allocation. Converting the lower bounds on absolute t to upper bounds on the conventional two-sided t-test P values uses d−i−j degrees of freedom. Benjamini–Hochberg (BH) adjustment is monotone in the vector of input P values. Applying it to all 2,925 upper bounds gives conservative componentwise bounds under the **unchanged testing family**. Filtering the measurements again could change the family. A worst-case conventional test output does not supply a new calibrated P value after selecting exclusions. This sensitivity calculation does not attach a probability to any deletion.

## Audit and rerun

[Original paper](https://insight.jci.org/articles/view/176383), Table 1, Fig. 2 and Statistics. [Value workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), sheet `Fig2 B.D+Fig3`, row 66 EDA2R, 65 RGMA and 27 ART3. Both the paper and workbook were inspected. The panel uses the P05/P07 definition, with both sites above 50% detection and below .05 by site-wise BH, same sign. No new participant measurements or independent replications.

[First forecast](../pqtl-followup.md) at 02:13, [test precision forecast](../l04-precision.md) recorded locally at 02:36 after seeing group statistics. The latter was uploaded after computation. At 02:37 the first run tried to calculate a t statistic with one person left per group, giving division by zero. Excluding that undefined case produced the reported tables at 02:37:36. At 02:38:10, independent refits at all 119 extreme configurations reproduced the analytic t bound within 7 × 10⁻¹⁵ for EDA2R. A further 11,900 random artificial configurations respected both bounds. The search across 40 proteins and deletion sizes reuses a single cohort.

Download the workbook separately. Run with Python 3.12, pandas, openpyxl, NumPy and SciPy.

    python delete.py /path/to/jci.insight.176383.sdval.xlsx /path/to/new-tables
    python verify.py

[Analysis](delete.py) · [Synthetic check](verify.py). No patient-level observations are read or produced.
