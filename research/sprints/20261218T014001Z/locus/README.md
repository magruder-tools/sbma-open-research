# Can a blood assay pick up the chromosome that carries the SBMA mutation?

AI-assisted, preliminary · 18 December 2026 UTC · [Sources and replay](methods.md) · [Linkage and founders](linkage.md) · [Wider prediction and its failure](projection.md)

**Decision for an EDA2R replication.** Genotype a local EDA2R coding variant, rs1385699, alongside the AR repeat and the relevant local haplotype. Measure the same samples with a second assay and, where analytically possible, an independent measure of the extracellular protein. Predefine how the effects of age, family and handling will be separated. A comparison solely between families carrying expansions and unrelated controls could mix a disease effect with an inherited assay difference.

**Why now.** In an unrelated study with two assays of the same target on the same participants, one common X variant gives a large association on one assay and almost none on the other. A variant 402 bases from the end of the reference AR CAG tract also predicts that first reading. The variants travel together often enough to offer an explanation. The genotypes and haplotypes of the SBMA study groups are unknown. We have no estimate here of an effect of repeat length on EDA2R or of the fraction of the SBMA signal explained.

## L01 | A local association missed by a catalog search

The [01:44 prediction](../opening.md) was that local genetics could affect measured EDA2R. After an [inconclusive catalog search](../pqtl-forecast.md), direct inspection at 02:12–14 found the signal. [Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/) used Olink OID21451, a target of interest in the [SBMA blood study](https://insight.jci.org/articles/view/176383). UK Biobank (UKB) discovery and replication subsets support an association with rs73221564 T at about 0.93% frequency (−1.304 and −1.195, ST9 row 4651). There is also a distant X signal, rs768212172 (row 4650).

The individual-level fine-mapping analysis in discovery places a common coding variant, rs1385699 T, in a separate signal with posterior inclusion probability .9858 (ST16 row 9691, conditional coefficient −.0846, SE .0060, frequency .8077). Six cis signals appear at rows 9690–95. Genotype and protein residuals were standardized for fine-mapping. The two types of coefficient are on different scales. Neither gives a raw SBMA log₂ difference. A high model-based probability depends on the candidate variants, phenotype and model. It cannot tell us whether an assay measures binding or abundance.

**Impact 5/10.** Strong evidence for local association, weak evidence of confounding in SBMA. Include a genetic control. [L04](../deletion/) separately shows why a few extreme controls are a poor explanation of the NIH difference under its two-group reconstruction.

## L05 and L05b | The two instruments disagree in the same people

[Prior work by Nicholas et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12847899/) identified protein-altering variants associated with platform discordance and adjusted selected proteins. We asked whether this also matters for EDA2R, listed as XEDAR in Supplementary Data 2. We inspected the study, its workbook and the [deposited MESA summary statistics](https://doi.org/10.5281/zenodo.17642645). The comparison was selected after UKB. We predicted attenuation before reading the MESA coefficients at 11:16, then inspected both at 11:42.

| Variant and coded allele | Frequency | Olink β (SE) | SomaScan β (SE) | Minimum absolute z for difference |
|---|---:|---:|---:|---:|
| rs1385699 T, EDA2R R57K | .6753 | −.3303 (.0262) | +.0298 (.0342) | 5.96 |
| rs5919162 G, same credible set | .6723 | −.3292 (.0260) | +.0468 (.0339) | 6.27 |
| rs5918598 A, second visible set | .01536 | −.7038 (.0730) | −.3057 (.0933) | 2.39 |
| rs6152 A, AR E213= | .2385 | +.1614 (.0254) | −.0600 (.0322) | 3.84 |
| rs2497935 G, AR haplotype marker | .3221 | +.2714 (.0268) | −.0273 (.0344) | 4.88 |

These are marginal coefficients on separately transformed and adjusted measurements in 1,889 people. Same allele and frequency at every matched variant. The largest possible standard error of a difference using the two reported errors is their sum. At rs1385699 this gives a two-sided normal-approximation P of at most 2.46 × 10⁻⁹ or .000012 with Bonferroni for the 4,869 matched cis variants. rs6152 **fails** that correction (.589). We cannot compare the raw concentration effects. The comparison addresses this one target and no wider search across proteins.

The rarer rs5918598 points lower on both platforms (SomaScan nominal P=.00108). Its platform difference is less convincing after selection. The UKB rs73221564 row is absent here. In 1,930 paired measurements overall, transformed Pearson r=.247 (approximate 95% interval .204–.288 under independent sampling). Subgroup estimates range from .210 to .274, heterogeneity P=.881. In the 1,889-person limit-of-detection table **neither assay has any readings below its limit**. Poor agreement persists where a simple detection floor offers little explanation.

**Impact 6/10.** High confidence for heterogeneity of the reported coefficients. Separate normalization, assay specificity, binding to different forms, protein principal components, true protein regulation or noise could contribute. An opposite sign near zero offers little evidence of a genuine reversal. Neither platform earns automatic preference.

## L05c–d | Can adjustment rescue the agreement?

**11:16 forecast, 12:20 calculation.** We expected the two lead variants alone to be insufficient to lift r to .60 and age to account for some apparent agreement. The necessary joint covariance matrix is unavailable. The calculations below illustrate scale **under an additional assumption** and are not estimates of adjusted agreement.

* If the marginal assay correlation and genotype partial correlations all applied after the same adjustment, projecting out the two lead variants would move .247 to about .257–.259 for genotype correlation between −.316 and +.316. Allowing it to reach ±.75 still gives at most .292. More extreme dependence can break the forecast. The published pruning rule motivates the first range but does not guarantee it after adjustment.
* The age associations imply partial correlations of .266 (SomaScan) and .572 (Olink), assuming ordinary regression. If the assay correlation were also .247 after the same plate and site adjustment, removing age alone would reduce it to .119. Sex associations in those separate logistic models are weak (P=.66 and .66).
* A **direct test** needs both transformed readouts, age and genotype in the same analysis set and covariate model. Report agreement before and after each adjustment. The scenarios mix statistics from different models and sometimes different participants.

**Impact 4/10.** A reason to ask for a particular comparison. Low confidence in the actual adjusted value. Agreement within a single age group or family could be quite different.

## L05e–f | A missing annotation on chromosome X

**11:28 observation, 12:20–22 verification.** All 149 X rows in the Olink cis table and all 146 X rows in the SomaScan cis table carry NA in *both* the protein-altering and Ensembl consequence fields. This spans 24 Olink and 19 SomaScan probes. The PAV field is NA on 580 of 12,608 and 520 of 10,172 valid autosomal rows respectively. A first count included three and one additional nonvariant lines among autosomes. We excluded those after direct XML inspection. The X counts were unchanged.

**Why it matters here.** ST5 row 8631 contains rs1385699 in an Olink-only 20-variant credible set. MESA gives it only .066 posterior inclusion probability. The authors’ PAV adjustment sheets do not provide a check for this variant. The relevant forward-strand C>T substitution is coding G>A on the reverse strand. It changes AGA to AAA, Arg57Lys. An initial diagnostic calculation wrongly inserted forward T into the transcript. The corrected strand check agrees with both Ensembl VEP and [reviewed UniProt Q9HAV5](https://www.uniprot.org/uniprotkb/Q9HAV5/entry), residue 57 of the extracellular second TNFR cysteine-rich repeat, adjacent to Cys58. This does not locate any assay epitope. Both arginine and lysine are basic residues.

**A second trap.** At this same row, ST5 column K reports .3247, while the deposited effect allele T has frequency .675318 and the same negative coefficient. For all 110 matched comparison rows examined, K fits the **smaller** of the two frequencies at the displayed precision. Only five of 21 EDA2R rows directly match the effect frequency. Values just above .50 occur elsewhere, so use the explicit allele field in the deposit. Do not orient effects from the workbook frequency alone.

**Impact 6/10.** High confidence in the cell and consequence checks. An NA could reflect an annotation pipeline limitation. The gap motivates a genotype-sensitive analysis of this assay pair. It does not invalidate the statistical association or show what caused platform discordance. Potential 7/10 if a measured local genotype difference materially changes an SBMA replication.

[Linkage, repeat and dosage checks](linkage.md) · [Sources, assumptions, scripts and exact locators](methods.md)
