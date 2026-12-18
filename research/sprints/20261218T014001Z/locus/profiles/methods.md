# L02–03 | Data and reproducibility

AI-assisted, preliminary · 18 December 2026 UTC · [Findings](README.md)

## Sources inspected

1. [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383) and [supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) as `data.xlsx`. Use `Fig2 B.D+Fig3` A3:H5864 and `Fig4` A3:F1222. Key case–control rows are 13, 27, 65, 66, 131 and 168. Creatinine rows 7, 25, 58, 67, 328 and 1011. NIH has 15 cases in this analysis. UCL denominator and adjustment issues are [discussed separately](../../traits/). The t-implied partial correlation at UCL uses 14 df from the t and P pairs. We keep it separate from the r column. There is no new precision for an individual patient's value.
2. [Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/) and [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx) as `sun.xlsx`. Use ST3 and the [R10 matching rule](../../assay/context/) on the full screen. ST10 is the combined analysis, threshold 1.7 × 10⁻¹¹. Exact marker in K and coefficient in M, EDA2R at rows 7715 and 7717. ST16 C conditional top variant rs78378222 at 1965, 9689, 11597 and 17739. These fit different models. Sun and subsequent UKB analyses reuse participants. Catalog hits with unknown alleles were not pooled as independent evidence.
3. [Loya et al., Quickdraws](https://pmc.ncbi.nlm.nih.gov/articles/PMC11821521/), Methods on calibration, [Oxford directory](https://www.stats.ox.ac.uk/publication-data/sge/ppg/quickdraws/) and GWAS catalog studies [GCST90469067](https://www.ebi.ac.uk/gwas/studies/GCST90469067) EDA2R, GCST90468370 ART3, GCST90470463 RGMA, GCST90468894 CST3 and GCST90468067 creatinine. The clinical chemistry n=394,642 differs from the protein n=47,745. Within-study measurement and sample overlap matter. The protein files use chromosomes 1–22. They cannot settle the [X-chromosome question](../).
4. The relevant local sources are [plasma protein](https://www.stats.ox.ac.uk/publication-data/sge/ppg/quickdraws/plasma_protein/sumstore/) and [blood chemistry](https://www.stats.ox.ac.uk/publication-data/sge/ppg/quickdraws/blood/sumstore/), specifically `MANIFEST.sha256` and `exact.zarr`. Downloaded blocks were checked against the original SHA-256 manifests. The manifests themselves are pinned by hash. Only public aggregate data were used.

## Reproduction

Python 3.12, numpy, pandas, scipy, requests, openpyxl, numcodecs 0.15.2. Run within this directory of the branch so the checked [site map](../../assay/diagnostics/offsets.py) is importable. Python assertions should remain on.

```sh
python -B sumdata.py cache data.xlsx
python -B compare.py data.xlsx sun.xlsx cache
python -B controls.py data.xlsx sun.xlsx cache
python -B original.py cache
```

The first three scripts reuse a local cache of reference arrays and relevant score blocks. The final cross-check optionally streams five complete public files without keeping the originals. Allow about 2 GB of additional transfer. If the Oxford store changes, a checksum failure calls for rechecking metadata and calibration before any reuse.

**Allele check.** Match exact rsID and verify GRCh37 16:20361950 C>T and 17:7571752 T>G. In each variant table a1 is the effect allele as checked against original rows. The two datasets use different indices. Original compressed summary tables are at `plasma_protein/association_statistics/qd_ukb_{trait}.sumstats.tsv.gz` and `blood/association_statistics/qd_ukb_Creatinine.sumstats.tsv.gz`. We streamed these numbered rows and verified the **entire compressed files** against the Oxford MD5 digests. Rows count the header as 1.

| Trait | Rows for rs36060036 / rs78378222 | Compressed MD5 |
|---|---|---|
| eda2r | 11333817 / 11669487 | `ac206a0af9b7dba7198fc1088c844b97` |
| art3 | 11333817 / 11669487 | `811d2aeeab608822e05d02508ba1dbb6` |
| rgma | 11333817 / 11669487 | `ecaf1612b8f16d6bece87c122d9770ae` |
| cst3 | 11333817 / 11669487 | `1c1314feaea6aec20324873434b401d1` |
| Creatinine | 11333891 / 11669562 | `2faf92ced6070d2cf001fcd01fcea2de` |

**Statistic check.** For a single variant let u be the reported `se_unit`, s the trait’s chromosome-specific `se_scale`, c the `chisq_scale` and z the stored value. The reconstructed SE is us, beta is zus, and the two-sided P is approximately 2Φ(−|z|√c). Applying the usual unscaled normal P directly to this stored z misses the study-specific calibration. For EDA2R rs36060036, z=−6.58062, β=−.0421356 and P=1.62 × 10⁻¹². Compare the original row. Keep the original P for the five-file verification. Rounding, missing values and variants omitted from cross-trait indexing are possible. The lead markers were present on all 40 targets.

**Controls.** All 39 other proteins were selected because the SBMA study reports their within-case creatinine statistics. This selection favors shared case–control directions. The 02:11 hypothesis named the disease statistics without locking a scale. We saw both t and difference rank summaries before specifying the control comparison at 12:39. We report both. To compare ranks, the common positive u for each variant cancels. Orient z × s across the 39 by multiplying by the sign of the corresponding EDA2R effect. Compare rank correlations and the number matching both disease signs with 10,000 frequency controls per lead. The original extension to subthreshold genetic effects and these controls followed inspection of the short sentinel lists. They are exploratory.

Controls are other-chromosome markers in the same block of 1,048,576 rows with all 40 effects finite and nonzero. Take the closest by minor allele frequency among the 12,000 nearest candidates. Maximum gap .00568 for rs36060036 and .00074 for rs78378222. Recheck with the closest candidate in each represented chromosome-by-Mb bin. The sparse panels have 153 and 133 bins. Separately examine ±500 kb, excluding the lead, and the 20 strongest neighboring EDA2R scores. The tested set includes 4,466 and 4,633 neighbors respectively. This reference is selected for convenience. It cannot calibrate permutation inference or represent a random sample of independent genomic loci. Individual P values are descriptive. We do not use them to claim a new disease association.
