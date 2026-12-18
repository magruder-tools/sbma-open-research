# Measured filtration fails a prediction from the genetic screen

**L11a–f · AI-assisted and preliminary · 18 December 2026 UTC** · [Methods and reproduction](methods.md) · [Genetic comparison](../renal/)

**Implication for SBMA.** Keep the discrepancy in the two SBMA protein panels open. A pattern that looks kidney-related in genetic data does poorly at predicting protein changes alongside measured kidney function. It would be premature to use either that pattern or cystatin C to assign the discrepancy to filtration. In the comparison data, an assay ID changes the interpretation of some correlations.

## L11c | Test in different people, with a different measurement

At 12:55 we predicted that proteins most positively associated with genetic markers of **lower** estimated filtration in [L09](../renal/) would correlate **negatively** with changes in measured filtration. We already knew the aggregate changes and headline proteins in [van Eeghen et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12043095/), a prospective study of hormone therapy in young people without CKD. At 13:00 we specified median over exact gene matches, then unique probes and cross-platform agreement. Individual candidate results had been seen by then. Results at 13:16.

The KNIGHT study measured GFR by iohexol clearance at baseline and three months. Its Supplemental Data File 5 reports the correlation of each protein change with the filtration change across both treatment groups together. These coefficients let us ask whether **the order across proteins** resembles that predicted from 200 genetic leads supported by both urea and cystatin measures.

| Restriction | Genes | Probes | Spearman correlation with measured-GFR change correlations |
|---|---:|---:|---:|
| All matches in the 40-protein SBMA set | 30 | 34 | **+.273** |
| One eligible assay per gene only | 26 | 26 | +.272 |
| Omit EDA2R, ART3 and RGMA | 27 | 30 | +.288 |
| Highest cross-platform agreement per gene | 30 | 30 | +.213 |
| Assay pairs with agreement ≥.50 | 13 | 14 | +.115 |

The predicted direction failed. Dropping any one protein from the first line gives +.226 to +.367. The corresponding rank correlations for creatinine-specific and cystatin-specific comparison sets are +.086 and +.626. The latter, a post hoc observation, also tracks the estradiol-change profile (+.484). [All comparisons](transfer.csv) include other traits, clamp sensitivity and small subsets. Shared endpoints, clinical sampling error, many comparisons and correlated proteins make the observed magnitudes uncertain.

**Why the result could mislead.** There is simultaneous hormone treatment, change in body composition and change in renal physiology. A difference between treatment groups can generate a pooled association even if there is none within either group. Short-term changes on SomaScan and lifelong differences on Olink can differ. In MESA the matched assays correlate only .247 for EDA2R, .598 for RGMA and .810/.806 for ART3. Within KNIGHT the corresponding measured-filtration correlations are −.083, +.371 and −.171/−.064. There is no independent SBMA replication here.

## L11a/b/d | Which denominator and which confidence threshold?

At 12:56 the first estradiol entry suggested a different denominator. We checked every P value, then at 13:11–15 checked rank arithmetic independently of P. [Summary](denominators.csv) and [derivation](methods.md).

| File 5 sheet | Implied n from r and P | P<.05 of 7,289 | BH q<.05 within sheet | Minimum q |
|---|---:|---:|---:|---:|
| Estradiol | 47 | 1,874 | 4 | .0092 |
| Testosterone | 46 | 2,860 | 1,407 | <10⁻¹⁰ |
| Measured GFR | 44 | 385 | 0 | .263 |
| Effective renal plasma flow (ERPF) | 44 | 265 | 0 | .932 |

The authors explicitly describe the correlation screen as exploratory without multiplicity correction. Lack of a discovery after adjustment neither rules out a true signal nor invalidates the prespecified physiological endpoints. **It does limit how one should use the list.**

The sample flow in the [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12043095.1/jci-135-190850-s232.pdf), p. 15, has 52 at baseline, 46 at follow-up and 44 included. The main text under Missing data and Figures 6–8 would suggest 43 for proteomics. A [later report](https://pmc.ncbi.nlm.nih.gov/articles/PMC13017452/), Fig. 1, says all 44. For a standard unweighted rank correlation, even with arbitrary ties, the first 50 GFR results each require at least 44 observations at workbook precision. One estradiol coefficient alone (B4048) excludes every size through 46 with a 10⁻¹² allowance. At 10⁻¹⁰ this latter exclusion fails. See the [exception search](rare_grid.csv).

A larger analyte-specific sample, different inclusion dates, repeated observations or a different analysis could matter. An observation count need not equal a count of people. A per-sheet record of inclusion, missingness, tie treatment and the definition of change would be sufficient to start resolving this.

## L11e | Same hormone results, different numeric formatting

At 13:14–18 we checked the [insulin study supplement](https://doi.org/10.6084/m9.figshare.30589352). It repeats all 14,578 hormone coefficient and P pairs exactly. The new clamp correlations give n=29 as described. The [urate report](https://pmc.ncbi.nlm.nih.gov/articles/PMC12995700/) also uses KNIGHT alongside another cohort. Count the KNIGHT component once.

After aligning by AptName, **4,296 and 4,686** moderated t values in files A and B differ from the earlier files. All discrepancies fit multiplication by a positive power of ten. For example file A C2 is −79,986,520,704,877 compared with −7.9986520704877. The effect in file B A6 also changes scale. In both files all raw and adjusted P entries agree to 10⁻¹². This looks like loss of decimal separators in some exported cells. It does not establish which step produced it or that any published test used those inflated values. Use the earlier contrasts for reuse and check current versions. [Column audit](decimals.csv)

## L11f | One row can point to several assays

The texts give 34 and 35 differentially expressed proteins also nominally related to GFR or ERPF. At 13:15–24 we compared these lists with Files 1, 2 and 5 and Supplementary Fig. 2. At adjusted P<.05 the treatment lists have 49 and 356 probe IDs, sharing 12. The 393-probe union has 36 GFR and 44 ERPF nominal hits. Collapsing after selection gives 32 and 40 genes. Collapsing first gives 34 and 41 and can join different probes. Neither procedure reproduces both totals. See [alternate ID rules](intersections.csv). The two-arm-only regions in Fig. S2 have no printed counts. The surrounding numbers leave no room for the full 12-probe overlap.

After noticing PSA and SOD3 we read all 69 rows of Tables 2 and 3. **Seven in each table have no single match anywhere in the 7,289 assays** for the three printed coefficients together under ordinary rounding. Thirteen of those 14 still fail at twice the tolerance. For 13, all three numbers individually match probes of the named gene. For the remaining TXD12 row an estradiol coefficient matches if its sign is reversed. Among the 55 with a match, 54 also pass the same-probe treatment and kidney criteria. Two distinct ERPF rows for Elafin and HBD-4 legitimately round to the same values. [Row audit](triples.csv)

* In Table 3 MMP-7, ERPF −.38 matches seq.2789.26. Its hormone correlations round to −.24 and +.05. The printed +.32 and −.46 match seq.8475.15, whose ERPF correlation is **+.26**.
* In Table 2 PSA, the kidney coefficient matches seq.13699.6 while the hormone pair matches seq.8468.19. For SOD3 the corresponding IDs are seq.8463.2 and seq.5660.51.
* For SBMA-related work, keep the cross-reactive GDF-11/8 reagent seq.2765.4 separate from both single-label MSTN reagents seq.12077.32 and seq.14583.49. A similar rule applies to the two ART3 probes.

The file and table can be different summaries of the same target. These checks cannot identify a particular merging procedure or assign fault. Reagent-by-column IDs and a table-generation script could resolve the ambiguity.

**Current relevance.** L11a/b/d/e 3/10 for researchers reusing reference data. L11c/f 4/10 for assay choice and interpretation. High confidence in the numerical checks against the inspected versions, modest confidence in transfer across platforms, low confidence in a mechanism. A simultaneous longitudinal measurement of these proteins, measured filtration, lean tissue and hormones in SBMA would be more discriminating. The immediate economical check is arm-specific same-probe correlations in the existing hormone study.
