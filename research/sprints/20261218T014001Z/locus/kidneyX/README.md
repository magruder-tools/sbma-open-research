# The kidney signal and the EDA2R assay signal meet on chromosome X

**L10a–c · AI-assisted and preliminary · 18 December 2026 UTC** · [Local protein signals](../) · [Autosomal comparison](../renal/)

**Check both genotype and assay.** A male-specific genetic association with creatinine-derived filtration occurs at a marker that strongly predicts the Olink EDA2R reading. The paired SomaScan estimate is close to zero. Its kidney effect in the general population looks too small to explain the large within-case correlations in SBMA at a plausible creatinine spread. These are two different problems for study design.

## L10a | A weak negative control gets weaker

**12:54 prediction after seeing a search hit, 12:55–57 results, 13:05–07 correction.** [Scholz et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10794254/) previously reported a male-specific creatinine-based eGFR association in the AR/EDA2R region. Table 1, locus 4 and [Supplementary Data 4 row 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC10794254.1/41467_2024_44709_MOESM4_ESM.xlsx) give a male P of 3.8 × 10⁻⁸, female P of .417 and interaction P of .00147. The credible set contains 537 variants. The paper discusses both AR and EDA2R. It supplies no direct link to the pathogenic repeat.

Our initial check found a blood urea nitrogen (BUN) P of .993 in Supplementary Data 5a, row 6. The original male BUN file marks that estimate **invalid for too few studies** (seven, n=10,704). It cannot support a conclusion of renal specificity or its absence. The nearby usable rs6624254 result has n=20,213 and P=.683. None of the seven traits is cystatin C. The cystatin comparison remains untested here. Serum urate does associate, but with marked heterogeneity (male rs189618857 P=.00077, I²=.789). CKD is itself defined by the eGFR threshold.

## L10b | Same genetic marker, different protein readouts

**13:03–05, post hoc.** We joined exact alleles across the [CKDGen X study](https://ckdgen.imbi.uni-freiburg.de/datasets/scholz-et-al-2023/) and [MESA paired-platform study](https://zenodo.org/records/17642645). The kidney and protein coefficients have different units. Protein estimates pool sexes. They are not effects in SBMA.

| Marker, effect allele | GRCh37 X position | Male log eGFR β | Female β | MESA Olink β | MESA SomaScan β |
|---|---:|---:|---:|---:|---:|
| EDA2R rs1385699 T | 65,824,986 | +.001858 | +.000191 | −.3303 | +.0298 |
| Kidney lead rs189618857 A | 66,156,010 | +.002962 | +.000515 | −.3267 | +.0206 |
| Nearby rs6624254 G | 66,278,249 | +.002899 | +.000450 | −.3003 | +.0107 |
| AR rs6152 A | 66,765,627 | −.001919 | −.000062 | +.1614 | −.0600 |

The kidney lead maps to GRCh38 X:66936168 T>A by the major X chain. Even an upper bound for the standard error of the difference between assays, .02733 + .03549, gives an absolute z of 5.53 for the displayed coefficients. Their normalization, binding, handling and precision can differ. This does not identify the concentration of the active molecular form.

In [1000 Genomes](../methods.md), centering within source panels, the A allele at the kidney lead has signed r=+.781 with rs1385699 T and −.522 with rs6152 A. In the EUR reference these are +.739 and −.661, or +.797 and −.703 using male copies alone. Thus **the observations are linked**. The nearer AR marker need not act through the repeat. A protein assay strongly influenced by the local coding variant could track the neighboring association. A second, physiological explanation for the kidney result such as altered creatinine production could coexist. The direction alone cannot separate these possibilities.

**Current impact 5/10.** High confidence in marker identity by position and alleles and in the assay contrast. Low confidence in the molecular mechanism. Record local X background across cases and controls and compare assays in the same samples. Investigators should distinguish genetic effects on the analyte from effects on its measurement. It would take actual genotypes and paired measurements in affected men to raise this to 7/10.

## L10c | A generous scale comparison

**13:04 prediction, 13:05–08 calculation.** Remove the need to assume a transferable protein effect by allowing an extreme scenario in which genotype predicts the protein perfectly. If a binary genotype has frequency p and shifts mean log creatinine by d, its contribution to the standardized covariance via the difference between group means is bounded in magnitude by

    |d| √[p(1−p)] / SD(log creatinine) ≤ |d| / [2 SD(log creatinine)].

This follows by decomposing covariance into between- and within-genotype terms. The protein difference in SD units times √[p(1−p)] is the protein–genotype correlation, whose absolute value cannot exceed one. The bound covers only the **between-genotype component**, under an assumed d. Many pathways can affect the within-genotype component.

The CKDGen analysis used natural log eGFR and male genotype coding 0 or 2. For a fixed age and the lower-creatinine segment of the [2009 CKD-EPI equation, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC2763564/), the log slope is −.411. If the *allelic log eGFR contrast* transfers to the comparison population and operates as a common location shift in this segment, |d| = 2 × .00296169 / .411 = .01441. The higher segment (−1.209) implies a smaller shift. With log SD .10 the largest absolute contribution is **.072**, or .054 using the reported frequency. With |β| increased by 1.96 SE the first bound is .098. This is a sensitivity calculation, not a confidence interval for SBMA.

Why use .10? [Blasi et al., Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10570332/) report baseline serum creatinine quartiles 45.35 and 60.85 μmol/L in 71 affected people. With at least 17 on each side, even setting all other log values at the midpoint and the tails at the two quartiles would give an SD with divisor 71 of at least ln(60.85/45.35) √[17/(2×71)] = .102. This Italian series is a **scale reference**. The UCL and NIH spreads remain unknown.

A .718 contribution on the log scale would require log SD ≤.0101 under the central assumptions. The published [UCL r of .718](../../partial/) is not established to use that scale. Even a true population bound would not bound a realized small-sample correlation. Nonlinear shifts across the equation knot, genotype by disease interactions, selection, different covariate adjustments and age structure could alter this comparison. This challenges a proposed magnitude. It cannot exclude a stronger disease-specific effect or a chance association.

**Current impact 4/10** for prioritizing explanations, high arithmetic confidence conditional on the model, low transport confidence. Start with the observed SD on the actual analysis scale and paired allele-stratified summaries. Do not add these linked estimates as if independent.

[Data, complete allele checks and replay](methods.md) · [Reference LD](linkage.csv) · [Scenario grid](magnitude.csv)
