# What the public AR counts can establish

AI-assisted exploratory checks, 18 December 2026 UTC. All calculations use aggregate observations or public catalog annotations. A repeat call does not establish a clinical diagnosis.

## G09 · One Quebec observation, two very different numbers

[De Mori et al.](https://doi.org/10.3389/fgene.2026.1964104) report one qualifying AR call among 992 men in CARTaGENE, **100.81 per 100,000** as a sample fraction. They also report **4.29 per 100,000** as male genetic prevalence and compare it with 3.33 elsewhere. Their methods select a lower interval bound for males to limit overestimation. The factor of 23.5 between the first two numbers can arise entirely from that choice. It supplies no estimate of how many male carriers develop SBMA.

Sections 2.1–2.3, 3.1–3.2, Tables 1–2 and Figures 2–3 describe a selected Quebec sample of 2,184 unrelated genomes with all four grandparents born in one country, no known rare neurological diagnosis at entry and ExpansionHunter 5 calls. Table 1 places AR at 38+, with 35–37 separate. Recruitment ages were 40–69. The exact count at the boundary and any conversion from the software's repeat unit are unclear. If 79/199,473 from [Pounraja et al.](https://doi.org/10.1038/s41586-026-10345-6) Table S2 were the fixed call probability in 992 independent men, the chance of at least one call would be 32.5%. This illustrates the limited resolution of one event. It assumes comparable calls solely for the calculation.

**Numerical reconstruction.** A uniform prior and binomial likelihood yield a Beta(2,992) posterior. Solve for the equal-density endpoints enclosing 95% probability. The lower endpoint rounds to the published 4.29. Other defensible interval choices give different answers.

| Symmetric beta prior | 95% highest-density interval per 100,000 | Equal-tail 95% lower end |
|---|---:|---:|
| Uniform (1,1) | 4.29 to 478.99 | 24.40 |
| Jeffreys (½,½) | 0.16 to 393.32 | 10.88 |

The 2022 [binom.bayes source](https://github.com/cran/binom/blob/c79bce79608360a7b617af3362cf824d082f6878/R/binom.bayes.R#L1-L8) defaults to Jeffreys and highest density. These are mathematical reconstructions. The paper names the function but does not specify its arguments in §2.3.2.

**Checks against other rows.** Taking 1, 3, 4 and 4 expanded alleles among 4,368 at ATXN2, DMPK, C9orf72 and FGF14 from §3.1, the same uniform-prior lower bound q, then 2q(1−q), reproduces all four entries at published precision (1.94, 32.64, 55.28 and 55.28). The original test used 2q and missed the last two by 0.02. The refinement uses the unapproximated heterozygote expression given beside 2q in §2.3.2.2. Separately, one reported female carrier among 1,192 women gives (1/2,384)² × 100,000 = 0.0176 under the paper’s recessive model, consistent with 0.018.

**Assessment.** Current impact 4/10 for interpreting carrier counts. Confidence 9/10 for numerical compatibility, lower for the exact settings used. Potential 5/10 if the verified convention changes pooling of regional estimates. One event cannot set an age-specific disease risk.

## G10 · Which AR repeat was counted?

**One missing input.** Pounraja et al. describe curating 7,046 loci using a GangSTR v13 reference of 832,380 entries and disease targets. Their Table S1 gives AR motif CAG, thresholds 36 and 38. The [v2.5 reference list](https://github.com/gymreklab/GangSTR/blob/e368b9f4dbf7ab7585036a5ff2e68480d0623c80/README.md#L254) links an hg38 file with exactly 832,380 entries, 41,930 on chrX. **No primary interval covers the AR repeat, even with 1,000 bases of tolerance.** Its closest entry ends 1,637 bases upstream. Thus simple subsetting of this file cannot reproduce the AR definition. Adding or editing disease targets is compatible with curation. We did not recover the specific edited interval from these sources.

* [ExpansionHunter v4.0.2](https://github.com/Illumina/ExpansionHunter/blob/v4.0.2/variant_catalog/grch38/variant_catalog.json) and [v5.0.0](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/variant_catalog/grch38/variant_catalog.json) both specify GCA on X at the [zero-based half-open](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/docs/04_VariantCatalogFiles.md) interval [67,545,316, 67,545,385), 23 reference copies. [Tang et al.](https://doi.org/10.1016/j.ajhg.2017.09.013) Table 1 gives CAG at 67,545,318–67,545,383, 22 units if inclusive. [Sasako et al.](https://doi.org/10.1210/clinem/dgae302) explicitly subtract one from the GCA count to report CAG. Under that convention 38 CAG requires 39 GCA. An unconverted 38 GCA would mean 37 CAG.
* Positive controls at FMR1 on chrX and DMPK match after converting starts by one base. Among 24 simple single-interval v4.0.2 entries, seven lack a match within one base and two (AR, TCF4) lack a match within 1,000 bases. This compares stock catalogs, not individual cohort configurations.
* Pounraja et al.’s published peer-review reply, lines 191–194, already offers coordinate differences for shifts in AR and ATXN3. Recovering the actual AR catalogs, transformations, ploidy and output units would test that explanation. An offset does not by itself account for the much larger exome tail. [Fratta et al.](https://doi.org/10.1016/j.neurobiolaging.2013.07.015) §§3–4 also saw fragment sizing 3–4 repeats below sequencing in their UK series (40 cases and 93 controls), discussing laboratory calibration. That finding does not justify a universal correction to other assays.

**A limited test of missing calls.** [UK Biobank Category 185](https://biobank.ndph.ox.ac.uk/showcase/label.cgi?id=185) identifies DRAGEN 3.7.8 and ExpansionHunter 4. The linked [3.7 guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/dragen-bio-it/Illumina-DRAGEN-Bio-IT-Platform-User-Guide-1000000141465-00.pdf) p. 153 describes ≥10× locus coverage and selectable repeat catalogs. Page 178 describes ploidy assignment. Neither page establishes UKB settings or actual locus depths.

The [public caller and sensitivity check](depth.md) overturn a tempting shortcut. At illustrative mean depth 15, a single-site count below ten appears to predict about 14,872 male losses, near the minimum 13,435 inferred from G04. The stand-alone caller estimates depth from eligible starts across both flanks. A model allowing paired reads at the same nominal depth and length 350 gives about 1,728 expected male losses from the depth gate plus at most 12.3 more in expectation from the boundary support gates. Results vary sharply with depth and fragment length. Request losses by sex, effective depth, filter reason and locus before assigning a mechanism.

**Assessment.** Current impact 5/10 for deciding which metadata to obtain before attempting replication. Confidence 9/10 for the stock-catalog gap, 2/10 for attributing any particular cohort discrepancy to it. Potential impact 6/10 if an unconverted offset changes near-threshold calls. The exact disease-locus definitions are the main missing input.

### Replay

Use Python 3 with NumPy and SciPy. Run `python3 calibration.py` offline. Run `python3 catalogs.py` for three public GETs with SHA-256 checks or `python3 catalogs.py DIRECTORY` using the first three files named in [sources.tsv](sources.tsv). See the recorded [numerical output](calibration.txt), [catalog output](catalogs.txt) and [prediction chronology](forecasts.md). Point estimates and confidence limits depend on the model and eligibility assumptions.
