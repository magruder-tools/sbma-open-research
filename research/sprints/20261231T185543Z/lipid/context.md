# Could changes in blood or sample handling mimic falling S1P?

**Check processing history before attributing the signal to muscle.** A common shift across all samples at the second visit would leave the ratio of mean percentage retentions unchanged. What matters for the reported group separation is whether the *change* in conditions differs by progression group. Nothing in the graphs establishes that it did.

### What size of effect would be required?

Jung et al. report mean individual percent changes of −23.8% and +5.5%. Adding one after dividing by 100 gives mean final-to-initial ratios of 0.762 and 1.055. Their ratio is **0.722**. This is a ratio of mean individual ratios, distinct from the ratio of group means.

Suppose the true mean retention was identical and each group and visit had its own multiplicative measurement factor. If only the fast group's baseline samples were biased upward, a 38.5% excess could generate the observed separation. A 25% excess in that cell would yield relative retention 0.80, accounting for part of it. A uniform baseline bias across both groups cannot generate the observed relative contrast from no underlying difference. This illustration assumes all samples within each group and visit share the multiplier.

- In a human methods study, [Ceglarek et al.](https://pubmed.ncbi.nlm.nih.gov/24768784/) reported at least 25% higher S1P and sphingosine when EDTA whole blood stood for over 60 minutes at room temperature (abstract). This gives a plausible scale for a handling effect. It does not establish an effect in this cohort.
- [Brunkhorst et al.](https://doi.org/10.3390/ijms19051390) distinguished whole blood from separated plasma. In four healthy donors they found S1P and sphinganine-1-phosphate (SA1P) increased with time at room temperature before separation. Effects differed under refrigeration and after separation. Measured hemolysis markers did not explain the rise. The two reports differ on freeze–thaw effects.
- [Jung et al., supplemental methods](https://pmc-oa-opendata.s3.amazonaws.com/PMC13161591.1/jcn-22-327-s004.pdf) describe frozen storage, thawing, extraction, standards and calibration. The centrifugation after extracting plasma does not tell us the time from blood draw to separating plasma. A negative hemolysis flag alone would not rule out a delay effect.

**An inexpensive check.** If timestamps survive, summarize draw-to-separation times by visit and group, preferably showing the within-person difference. Check collection tube, fasting and activity, centrifugation, storage, analytical batch and run order. If SA1P was already measured reliably, joint movement could motivate a closer look at delay. It would not specifically diagnose it. Include blinded quality controls and use a reference lipid with demonstrated stability in that laboratory.

### Could androgen suppression explain everything?

There is reason to ask for exposure histories. A separate [Korean SBMA study](https://pubmed.ncbi.nlm.nih.gov/38400888/) with overlapping authors reported that 39 of 48 people underwent leuprorelin treatment over three years. No overlap or specific exposure in the S1P study is established here.

In a [prospective prostate cancer cohort](https://pmc.ncbi.nlm.nih.gov/articles/PMC6336960/) undergoing leuprolide-based androgen deprivation with initial bicalutamide, the estimated six-month difference in red cell count was −0.2 million/µL (95% interval −0.3 to −0.1). For scale, [Daum et al., Table 1 and Fig. 3](https://doi.org/10.1055/s-0040-1701205) report a mean 5.03 million/µL in healthy male donors and a positive plasma S1P association with red cell count across donors. Serum and plasma have different associations with platelets.

A deliberately simple proportional assumption gives about 4% lower S1P for a 0.2 difference, or 2%–6% across the comparison interval. Even if confined to one group it falls well short of the observed relative gap. **This is a scale comparison only.** The studies differ in disease, exposure, timing and measurement. Red cell count cannot be used as a mechanical correction. [Selim et al.](https://doi.org/10.1042/CS20110236) found a cross-sectional association with hematocrit but inconsistent plasma S1P restoration after transfusion. A [human red-cell export study](https://doi.org/10.1038/s41598-017-15043-y) found a role for apolipoprotein M in transfer to HDL. Total HDL cholesterol alone need not capture transport.

### Can another SBMA cohort resolve the source?

In [Tebbenkamp et al.](https://doi.org/10.1172/jci.insight.176383), the relative protein assay for APOM was modestly higher in SBMA in both male discovery groups (NIH +0.257, P = 0.175 and UCL +0.134, P = 0.304 on the log₂ scale). Eight of the 13 candidate labels were available at both sites. None met the dual-site criterion. An unmeasured lipid, carrier occupancy and longitudinal concentration cannot be inferred from protein abundance.

All six available cell-associated proteins from the [small panel](context-plan.md) had positive case–control estimates at NIH and negative estimates at UCL. Each comparison was uncertain. The proteins are related. This observation motivated a [separate blood-processing comparison](../plasma/plan.md), which excludes those six markers from its primary test.

[Scale calculations](results/scenarios.csv) · [Protein context](results/context.csv) · [Inputs](sources.tsv) · [Code](context.py). To rerun the calculations, add the JCI source workbook from the manifest to the input directory and run `python3 context.py /path/to/source-files /path/to/new-results`. The literature checks for Ceglarek and Kang use published abstracts. Other papers cited here were inspected as full texts.
