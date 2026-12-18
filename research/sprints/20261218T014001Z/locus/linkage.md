# The AR marker can tag a different X-linked gene

**L06a–d · AI-assisted, preliminary · 18 December 2026 UTC** · [Assay comparison](README.md) · [Inputs and replay](methods.md)

## L06a | Close to the repeat

**Post hoc, 11:29.** After seeing the extent of the EDA2R window, we checked the immediate AR repeat region. There is a strong Olink signal at a synonymous marker between AR repeats. The GRCh38 reference sequence has 22 consecutive CAG triplets at X:67545318–67545383 and a six-triplet run starting at 67545402. The marker X:67545785 G>A, rs6152, lies 402 coordinate units from the first tract’s end. Its association with Olink EDA2R is +.1614 (SE .0254, P=2.66 × 10⁻¹⁰), versus −.0600 (SE .0322, P=.0625) on SomaScan in the same study.

The older StuI marker is rs6152, Glu213= ([Bentmar Holgersson et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC5325831/), Introduction, restriction site on G). The label G1733A also appears in [PMID 28707146](https://pubmed.ncbi.nlm.nih.gov/28707146/), title. Relative to one transcript and build these definitions can be made precise. This is a **single nucleotide**, distinct from the multiallelic CAG length.

**Impact 4/10.** A reason to check inherited background. High confidence in coordinates and marginal association, low in any explanation involving SBMA itself.

## L06b | The direction predicted by linkage

[Hillmer et al. 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC3774421/), Table 1 and Figure 1, had already studied a haplotype spanning EDA2R and AR in male pattern baldness. That paper reports a European frequency of .71 for a common haplotype carrying rs1385699 T. We asked a different question. Could an effect limited to this EDA2R variant create an apparent association right at AR in a protein study?

**12:10–11 forecast after seeing coefficients, 12:16 calculation.** We expected rs6152 A to travel with rs1385699 C on some backgrounds. We used phased X chromosomes from the public 1000 Genomes Project reference. The last two columns center variants within each of the 26 source panels before pooling, limiting the influence of group differences in frequency.

| Reference group | X copies | T frequency | Raw r of A and T | Within-panel r | Within-panel change in T per A |
|---|---:|---:|---:|---:|---:|
| All | 3,775 | .665 | −.693 | −.447 | −.364 |
| Male only | 1,233 | .672 | −.701 | −.461 | −.366 |
| AFR | 1,003 | .044 | −.251 | −.225 | −.094 |
| AMR | 524 | .838 | −.658 | −.641 | −.687 |
| EUR | 766 | .804 | −.505 | −.507 | −.577 |
| SAS | 718 | .905 | −.698 | −.697 | −.702 |

EAS is nearly invariant at rs1385699 and omitted here. Broad panel labels are historical reference groupings. Each includes heterogeneous samples. No assignment of a patient or family to one of these groups is attempted.

The raw T difference for A versus G is −.768 across all panels together. Centering reduces this to −.364. Multiplying that slope by the observed MESA rs1385699 effect of −.330 predicts +.120 at rs6152 **under a single-effect model**. The EUR slope would give +.190, the AFR slope +.031. The actual +.161 is plausible on this scale. Reference panel choice alone can move the prediction substantially. Genotype residualization, ploidy, selection, phasing, additional signals and sampling variation all matter. A conditional association test needs the actual study genotypes or matched linkage estimates.

The common MESA lead rs5919162 and rs1385699 have within-panel r²=.960. Counting both as independent support would inflate the evidence. Public Ensembl LD for the rarer pair rs5918598 and rs73221564 returns r² of 1.00 in CEU, .494 in GBR and .495 in IBS. There are too few copies of the latter in the reference for a stable transfer. Do not declare these independent or interchangeable.

**Impact 5/10.** High confidence in the signed reference summaries. Moderate confidence that linkage is worth checking. Potential 7/10 if cases and controls carry detectably different local backgrounds and the disease contrast moves after adjustment.

## L06c | What is a copy on X?

**12:11 forecast, 12:20 calculation.** Among 4,869 MESA X cis frequencies, 4,121 fit an integer fraction over 3,778 and 4,760 fit over 3,778 or 3,776. A single denominator in the plausible physical non-PAR X range of 2,858–2,899 fits at most 16. Among four autosomal comparison targets, 36,285/36,623 fit over 3,778. ST1 reports 1,010 women of 1,930 participants and 1,889 in the genetic analyses. The physical range allows any sex distribution for the 41 omitted. These comparisons support doubled male coding **for reported frequencies**. Regression coding requires separate verification. Applying a published coefficient to one male allele could otherwise be off by a factor of two.

**Impact 4/10.** High confidence on arithmetic, incomplete evidence of the statistical model’s dosage convention. A reason to request the male-only coefficient and the exact genotype scaling.

## L06d | How far does the signal reach?

**12:16 forecast, 12:17–20 result.** The two MESA cis tables cover exactly the same 4,869 variants from X:65639441 through 67639256. Within the assayed part of AR (gene bounds X:67543353–67730619), 24 of 135 reach P<5 × 10⁻⁸ in Olink and zero in SomaScan (minimum .00655). Eleven differences survive a conservative paired normal test corrected for 4,869. The largest AR signal by Olink significance is X:67578269 C>T (+.2635 vs −.0405). The upstream rs2497935 G, one of the Hillmer markers, gives +.2714 vs −.0273. Both outrank rs6152. The signal is broad. The 1,933 significant Olink cis variants across the entire window represent linked results.

An initial apparent coverage difference arose from 346 additional Olink trans rows on X, around 48–58 Mb, strongest at X:54404242 T>C (P=1.18 × 10⁻¹⁹). The public trans table is thresholded. Absence does not mean zero.

**Impact 5/10.** High confidence in the extent of the published signal. At 12:17 we proposed a wider projection across this region, including the trans peak. A high residual after allowing for linkage would warrant a direct conditional test. [Follow the wider prediction](projection.md).

## Which SBMA comparison would settle it?

Prior SBMA work supports different founder backgrounds in [Japan](https://pubmed.ncbi.nlm.nih.gov/8872464/), [Scandinavia](https://pubmed.ncbi.nlm.nih.gov/10951525/), [an international survey](https://pubmed.ncbi.nlm.nih.gov/11436124/) and [Veneto](https://pubmed.ncbi.nlm.nih.gov/30351503/) (abstracts inspected). These papers do not supply the missing cross-tabulation here. In Veneto, similar repeat lengths within a haplotype make automatic adjustment for every AR proxy particularly risky.

Measure the local genotype effect **within control men first**. Then compare unrelated cases and controls with common support in age, ancestry and local genotype. Assess robustness across families and separately across sites, with family-level clustering. Within affected men, compare serial changes with baseline level differences. A stable genotype shift could distort the latter even if the former remain informative. A true response of the assay to disease could coexist with a genotype effect. A lack of overlap is a design limitation to report explicitly.
