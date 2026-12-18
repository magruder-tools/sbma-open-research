# Reproducing the Lee et al. source and expression audits

These scripts read publicly available records for [Lee et al., JCI 2025](https://doi.org/10.1172/JCI182955). They output aggregate estimates and diagnostic tables. The article, its supplemental workbooks, GEO counts and run metadata describe overlapping study material. Reading these records through different archives cannot supply independent replication.

## Quick checks

Use Python 3.12 in this directory with the packages in [requirements.txt](requirements.txt). The following checks read only the shipped aggregate tables. They also verify distinct-mouse product calculations against brute-force toy examples.

```sh
python src/b03_check.py results
```

To rerun the survival, histology or workbook checks independently, run the corresponding command. Each downloads the necessary source workbooks from PMC if missing and verifies their SHA-256 hashes. The workbook reconciliation can run without GEO.

```sh
python src/b01.py --inputs inputs --out recomputed
python src/b02.py --inputs inputs --out recomputed
python src/b04.py --inputs inputs --out recomputed
```

## Reconstructing the expression analysis

```sh
python src/run_spinal.py --stream --inputs inputs --out recomputed
```

The `--stream` option reads the required byte ranges of [the public GEO H5AD](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE264nnn/GSE264689/suppl/GSE264689_230926_ctype.h5ad). It uses a resumable block cache. The tested analysis used about 0.5 GB of cached source regions and 0.45 GB of derived counts and summaries, plus the source workbooks. Allow additional memory and storage during computation. A full run has many repeated draws and can take tens of minutes. No raw reads are required.

If the network endpoint does not support HTTP range requests, omit `--stream` to download the complete 3,002,884,324-byte H5AD. Alternatively place that file in `inputs/GSE264689_230926_ctype.h5ad`. The loader uses a complete local file first. Either path reads only the molecular count layer and the relevant annotations into the analysis. [Array hashes](results/B03_input_digests.json) pertain to the ordered genes, group labels and specific integer arrays, independent of archive packaging. The RNA run crosswalk reads the ENA archive and GEO series matrix as specified in [b03_runs.py](src/b03_runs.py). A changed public version should be investigated before interpreting a mismatch.

Use a fresh input directory for a fully clean reanalysis. Reusing one permits resuming from downloaded or cached files. In particular, the balanced-sampling program caches results in `inputs/b03/bal` by population, seed and repetitions. Changing code or source data requires a fresh cache. The two expression-sampling programs use a base seed of 182955 and 100 repetitions. The separate finite-pool composition checks use 100,000 draws. Unrounded floating-point differences can occur across numerical libraries. Workbooks and count data stay local in the chosen input directory.

## Reading the results

| Analysis | Where to start | Main outputs |
|---|---|---|
| Survival, grip and overlap | [B01](README.md) | [Survival](results/B01_survival.json), [outcomes](results/B01_outcomes.tsv) |
| Histology with missing mouse labels | [B02](README.md) | [Identification bounds](results/B02_identification.json), [count sensitivity](results/B02_count_imbalance.tsv) |
| Animal-level expression geometry | [B03](B03.md) | [Primary table](results/B03_geometry.tsv), [sampling](results/B03_balanced.tsv), [same-donor controls](results/B03_same_donor_summary.tsv), [held-out tests](results/B03_projection_checks.tsv) |
| Workbook reconciliation | [B04](B04.md) | [Mismatches](results/B04_mismatches.tsv), [all counts](results/B04_reconciliation.tsv) |

The pipeline program gives the execution order. `b03_prepare` checks the animal mapping, `b03_core` builds animal-level profiles and `b03_axes` tests directional alignment. `b03_balance` and `b03_mock` differ slightly in how they round mock arm sizes. Both use disjoint nuclei and products across distinct animals. The latter tests both outcomes on two scales. `b03_imputation` compares list directions and correlations. `b03_occupancy` computes fixed-depth detection probabilities. `b03_holdout`, `b03_projection`, `b03_abundance`, `b03_influence` and `b03_scale` are follow-up sensitivity checks. The output labels `Y_U` and `G_U` refer to distinct-animal estimates of younger proximity and contemporaneous WT gain. `complete5` indicates at least five nuclei per animal across all 18 mice.

[Forecasts](FORECASTS.md) distinguish choices made before seeing the relevant numerical result from later stress tests. Their dates are contemporaneous local records, with no third-party registration. None of the follow-up checks is an independent replication.
