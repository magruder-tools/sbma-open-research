# L01 and L05–06 | Inputs, checks and replay

AI-assisted, preliminary · 18 December 2026 UTC · [Findings](README.md) · [Linkage](linkage.md)

## Public inputs inspected

* [Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/), Methods on SuSiE, [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx) ST3 row 889, ST9 rows 4647–51 L:S, ST16 rows 9688–96 A:O (GRCh37 top variant, conditional effect and frequency in B, F and I). Inspection after the [catalog search](../pqtl-forecast.md). SHA-256 `e174964b81e0d16f84e485593d4b349e9c24790f60983724d4f9f37681938cc7`.
* [Nicholas et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12847899/), Methods on pQTL mapping, functional annotation and protein associations, [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12847899.1/41467_2025_67814_MOESM3_ESM.xlsx) as `mesa.xlsx`. SHA-256 `78d7d2b2cc6e722b2a62d1af1bcd61e21ac68d13a30147067144dac514a4ba92`. ST1 rows 3–6, ST2 row 1535 A:P, ST4 and ST5 columns A:E, G:O, S, U and AB, especially ST5 rows 8629–49, ST6, ST16 row 2433, ST18 row 2435 F:Y and PAV adjustment sets ST19–25. Exclude lines without chromosome variants from the ST4/5 counts (3784 in ST4 and 6839, 10975, 10977 in ST5). The direct XML script lists those lines separately.
* [MESA summary release 17642645](https://zenodo.org/records/17642645), readme and the two combined cis/trans compressed files in GRCh38. Both files streamed in full, 20,332,223 Olink and 25,288,271 SomaScan data rows. Checksums in [extract.py](extract.py) match deposited compressed MD5. The readme states EAF≥.01, but 371 EDA2R cis effect frequencies are below .01. A filter in another sample could differ. We retract any implication that this specific rule explains the absence of rs73221564. The paper includes plate adjustment in addition to variables listed in the readme. We cannot reconstruct the underlying regressions.
* [Ensembl GRCh38](https://rest.ensembl.org/) release 116, allele-specific VEP, reference sequences and exon coordinates, [GRCh37](https://grch37.rest.ensembl.org/variation/human/rs6152?content-type=application/json) matching positions, [pairwise rare LD](https://rest.ensembl.org/ld/human/pairwise/rs5918598/rs73221564?content-type=application/json). An empty LD response does not prove independence. [UniProt](https://rest.uniprot.org/uniprotkb/Q9HAV5.json) entry 186, sequence version 2.
* [1000 Genomes Project Consortium, 2015](https://doi.org/10.1038/nature15393), [phase 3 files](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/) GRCh37 chrX v1c, TBI and integrated call samples v3 panel. [IGSR terms](https://www.internationalgenome.org/IGSR_disclaimer). Only aggregate summaries of the open reference panel. No participants from an SBMA cohort are identified, genotyped or linked here.

## Run

Python 3.12, requests 2.34.2, numpy 2.5.5, scipy 1.17.0, openpyxl 3.1.5. Network access for source files. From this directory with a local copy of the MESA workbook, run

```sh
python -B extract.py olink qcache --extra OID21065 OID20115 OID21408 OID20346
python -B extract.py soma qcache --extra seq.5483.1 seq.12077.32 seq.14583.49 seq.19127.1 seq.10970.3 seq.7970.315
python -B paired.py qcache mesa.xlsx
python -B direct.py mesa.xlsx reference
python -B phase.py > phase.tsv
```

The first two commands transfer about 1.31 GB combined. The resulting files are filtered local subsets. The main target is OID21451 vs seq.3083.71. Four additional SBMA-related targets (RGMA, MSTN, HSPB6 and ART3) provide available autosomal checks. Three Olink probes and one aptamer have cis credible-set rows that match by platform, probe and chromosome-position-alleles. All 66 and 44 matches respectively agree on beta to 10⁻⁶. K matches min(f,1−f) to .000051. Outside those matches K exceeds .50 in 13 Olink and four SomaScan rows (maxima .5026 and .5016). Group-specific columns can exceed .50. For EDA2R the AFR and EAS values .858 and .001873 in row 8631 fit the C orientation better than T given the reference panel. Do not assume a universal minor-allele convention.

ST5 column U reports three EDA2R credible sets. A lists two distinct IDs. U exceeds the visible count for 76 of 1,036 Olink probes and 70 of 840 SomaScan probes with valid rows. Methods describe pruning sets in LD above r²=.1. We have no pre-pruning file to attribute the discrepancy. Report the two visible sets and keep the third unresolved.

## Calculation choices

* For a coefficient contrast, any covariance compatible with the two reported errors has absolute value at most their product. Thus the SE is at most the sum. Use a normal approximation with those errors treated as fixed. Tests are correlated and the protein was selected. The within-target Bonferroni calculation is a sensitivity check. The block from X:67444424 through 67557166 is an exploratory window around the four historical markers. The AR interval is limited to the actual cis coverage.
* Frequency checks require distance to the nearest integer below .00025 after multiplication by a candidate denominator. The tests support compatible coding only. If sex, X inactivation, missing data or genotype coding affect the regression differently, change the transport.
* The scenario calculations convert t to partial r via t/√(t²+df). For each test, solve for the df giving its reported two-sided t probability (near 1,859 for genotype, 1,919 for age). Let a and b be vectors of these correlations with the two assays. Under a single common residualization with covariate correlation matrix C and assay correlation r, removing the covariates gives (r−aᵀC⁻¹b)/√[(1−aᵀC⁻¹a)(1−bᵀC⁻¹b)]. Sweep 1,001 equally spaced correlations per range for two markers. Several statistics in this exercise actually use **different** residualizations. This explains why a numerical illustration cannot establish the adjusted agreement.
* Reference LD uses allele indicators X and Y. Compute the slope as the sum of centered cross-products divided by the sum of centered squares of X over chromosomes. Center globally or subtract the separate means in each component panel. The slope for one stratum is P(Y=1|X=1)−P(Y=1|X=0). In a single-tag model multiply the slope by the coefficient for Y to project the effect on X. The slope changes with group composition. Paired X copies and male-only checks overlap. The script reads only selected compressed ranges into memory, verifies the reference and alternate allele for each site, checks phasing, sex-specific ploidy and completeness, and emits no group comparison with fewer than ten copies of either allele at either marker. No chromosome-level output is saved.
