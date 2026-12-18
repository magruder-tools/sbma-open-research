# Two genetic comparisons show why a long list of matching signs can mislead

**L02–03 · AI-assisted, preliminary · 18 December 2026 UTC** · [Original predictions, 02:11](../../pqtl-forecast.md) · [Local X comparison](../) · [Public data and replay](methods.md)

**Decision.** Treat a TP53-like pattern in these data as unconfirmed. Keep a renal comparison in the study design. One kidney-associated allele tracks *higher* EDA2R, ART3 and RGMA. The SBMA case–control differences split in opposite directions across those proteins. Neither genetic comparison explains the profile as a whole.

## L02 and L03 | The original tests did not have enough hits

We selected two loci after seeing a GWAS catalog search for measured EDA2R. We asked how other significant protein associations compared with [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), using the allele associated with higher EDA2R to orient each comparison. We specified a minimum of five other mapped proteins.

* **TP53 region, rs78378222.** In [Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/) ST10, only FLT3LG also has this exact sentinel. It goes the opposite way to the two SBMA contrasts. Even looking at top markers in conditional ST16 adds only AXL and LYPD3. There are too few hits for the prediction.
* **UMOD region, rs36060036.** ST10 has 11 other matched proteins. The relevant creatinine statistics are available for only **one**, ART3. It has a strong positive correlation with creatinine at NIH. Its case–control contrasts are both negative. Only three of the 11 have estimates in the genetically predicted direction at both sites.

The [Oxford Quickdraws release](https://www.stats.ox.ac.uk/publication-data/sge/ppg/quickdraws/) gives exact variant statistics including results below the significance threshold. Among the 39 other proteins with reported SBMA creatinine comparisons we find zero other P<5 × 10⁻⁸ hits for the TP53-region variant and two for the UMOD-region one. The five-hit requirement still fails for these panels. This describes coverage under these choices. It does not rule out wider effects on proteins outside the panel.

**12:32–38 results, impact 3/10.** High confidence in the specified table matches. The studies share UK Biobank data. Counting multiple databases, statistical methods or neighboring variants as independent confirmations would be misleading.

## L02b–c | 31 of 39, against an expectation of nearly 32

**12:32 extension, 12:37–38 results, 12:39 control plan, 12:42 controls.** Since the intended tests were too sparse, we compared **all** 39 additional proteins with public blood-trait associations. All were selected on the SBMA side. We read the less significant genetic estimates too. The question changes from overlap of significant hits to coherence of a prespecified protein panel.

For the TP53-region marker, the allele associated with higher EDA2R predicts positive effects on 34 proteins. SBMA contrasts are positive at both sites on 36 proteins. **31** agree with the genetic direction at both sites. If labels were randomly paired while keeping those two counts, the expected number agreeing would be (34 × 36 + 5 × 3) / 39 = **31.77**. Even the smallest possible overlap of the two positive sets is 31. Thus the observed agreement is at the **minimum allowed by the margins**. The Spearman correlations of the genetic effects with the NIH and UCL case–control differences are −.176 and −.212. Using case–control t statistics gives +.049 and −.269.

As a separate control, take 10,000 other variants on different chromosomes in the same data block with the closest minor allele frequencies. Orient each by its own EDA2R estimate. **12.2%** match or exceed 31 directions. Using one per occupied 1 Mb bin gives 10.5% of 133. These are correlated empirical references. Many have a tiny EDA2R effect, so their orientation is unstable. The fixed-margin exercise and the control profiles answer different questions.

**Impact 4/10.** The tally is poor evidence for a common TP53 program. High confidence in the count, low in any conclusion about the pathway. Neither allele orientation nor p53 activation by muscle injury was measured in the SBMA groups.

## L03b–d | One kidney-associated variant is a useful counterexample

**12:36–38 results, 12:42–46 controls and verification.** In the Oxford release, the same allele of rs36060036 is associated with all five measurements below. We checked the variants against five original files, each with over 13 million aggregate rows and a verified MD5. The protein measurements use a different participant count and scale from clinical chemistry. A larger number is not necessarily a larger physical change.

| Measurement | T versus C, β | Reported P | SBMA case minus control, NIH / UCL | Within-case creatinine r, NIH / UCL |
|---|---:|---:|---|---|
| Creatinine | −.05704 | 1.46 × 10⁻¹⁶³ | — | — |
| CST3, Olink | −.05544 | 5.88 × 10⁻¹⁷ | — | — |
| EDA2R | −.04214 | 1.62 × 10⁻¹² | Higher / higher | −.721 / +.718 |
| ART3 | −.06005 | 6.03 × 10⁻²² | Lower / lower | +.908 / +.422 |
| RGMA | −.03992 | 9.54 × 10⁻¹¹ | Lower / lower | +.823 / −.029 |

Thus C tracks higher creatinine, the cystatin C protein signal and all three candidate proteins. Producing the three SBMA contrasts with a single shift **in this direction or its reverse** is impossible as a deterministic sign model. Other genetic effects, production, clearance, treatment or measurement differences can coexist. The CST3 protein assay is not itself a measured filtration rate. The NIH detection limits for ART3 and RGMA are a [specific concern](../../assay/).

Across all 39 proteins the UMOD-region allele matches both disease directions on 30. Here 33 genetic and 36 disease effects are positive. This is again the minimum agreement allowed by the margins. Of 10,000 frequency controls, 15.9% equal or exceed it.

| Site and creatinine statistic | Rank correlation with genetic β | With disease difference | With disease t | Creatinine minus disease t |
|---|---:|---:|---:|---:|
| NIH r | −.043 | −.234 | +.064 | −.107 |
| UCL r | +.204 | −.256 | −.062 | +.266 |
| UCL t-implied partial r | +.183 | −.256 | −.062 | +.245 |

The second and third numeric columns also use genetic β, oriented to higher EDA2R, as the common comparator. The apparent advantage over the NIH disease difference vanishes when using the disease **t**. The 02:11 forecast did not fix that choice. The NIH prediction fails this robustness check. The UCL differences are positive, but 21.3% and 24.0% of control profiles equal or exceed them. Removing ART3 leaves the NIH correlation with creatinine −.127 and the UCL estimates +.145 and +.117. The 20 neighboring variants with strongest absolute EDA2R scores within 500 kb have a median rank correlation of .974 with the lead protein profile. They contribute little independent information.

**Impact 4/10.** Moderate confidence in the negative specificity check, low in unmeasured clearance. A useful next test is to distinguish independent variants supported by both cystatin C and urea from variants specific to one filtration marker. Potential 6/10 if a wider comparison helps select negative controls or split physiological effects. A measured filtration study in affected men is a separate question.

[Methods, data access, full controls and code](methods.md) · [Why both UCL statistics matter](../../partial/) · [Testing local genotype effects](../projection.md)
