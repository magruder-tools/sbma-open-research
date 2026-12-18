# P57e · Reproduce the human muscle comparison

18 December 2026 UTC · AI-assisted, exploratory · [Interpretation](human.md)

### Inputs inspected

Download original files locally. Keep them outside the repository. The code reads public aggregate tables and de-identified public series, returning summary calculations only.

* [GSE41414](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41414), probeset 205623_at, checked against [Bernardini et al., Methods and Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC3585165/). Controls came from orthopedic surgery. The all-samples and deltoid-only analyses overlap.
* [GSE26276](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE26276), 8013384. [Shtilbans et al.](https://pubmed.ncbi.nlm.nih.gov/21375368/), PubMed record and GEO arrays checked. Use disease state and title to distinguish multifocal motor neuropathy (MMN). No assumption of matching across groups.
* [GSE122261](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122261), 3748957. Check the title, Overall design, series sample list, [processed matrix](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122261/matrix/GSE122261_series_matrix.txt.gz), [raw TAR directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE122nnn/GSE122261/suppl/) and [Le Gall et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8978001/). Checked linked BioProject PRJNA504424 via GEO search, study title, disease and investigator searches in GEO and PubMed. A separately labeled series could escape these searches.
* [GSE215364](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE215364) is the linear gene count subseries, nested in GSE215424. [Source TAR](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE215nnn/GSE215364/suppl/GSE215364_RAW.tar) contains ten geneCOUNT files. GSE215363 examines circular RNA and is not a second cohort. [Tsitsipatis et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9831722/), Bioinformatic analysis, Figure 1B–C, [Supplementary File 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC9831722.1/aging-14-204450-s002.xlsx). Use the age and sex fields in GEO. The larger clinical table also covers separate validation samples. For RNA gene labels we used the annotation column of GSE297069 verified against ENSG00000108602 in the authors' file. This uses no expression measurements from GSE297069.
* Human muscle age analyses follow the [M04 sources and definitions](../muscle/M04.md). Keep the sex-unconfirmed label for the bulk GSE167186 data. The labels and age gaps are imperfect.

### Commands

Use the [M01 dependencies](../muscle/requirements.txt), requests, and PyDESeq2 0.5.3 with anndata 0.11.4, pandas 2.2.3 and SciPy 1.17. Run from this directory in the complete sprint tree. For each of the four primary accessions, the first block fetches full SOFT text with the platform table and compresses it for local storage. Source updates can change the SHA-256 checks. Place the remaining files under inputs using original filenames. Use the [age input manifest](../muscle/age_inputs.csv) and [GSE297069 row](../muscle/data.csv) to populate the cache with the three age count matrices and metadata files and the specified annotation file.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p inputs cache checks
for n in 41414 26276 122261 215364
do
  curl -fsSL "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE${n}&targ=all&form=text&view=full" | gzip > "inputs/GSE${n}.txt.gz"
done
python -B inventory.py inputs
python -B human.py inputs cache/GSE297069_gene_expected_count.annot.txt.gz checks
python -B contexts.py inputs cache checks
python -B counts.py inputs checks both
```

[Inventory](inventory.py) compares the three sets of accession labels and checks the file count. If the TAR is absent it streams the archive (about 289 MB). [Primary estimates](human.py) use the normalized signals in the deposited arrays, mean over multiple probesets for comparator genes, one annotated probeset per platform for ALDH3A1, and log₂(CPM + .5) for RNA. Compare all sample-label assignments at original sizes using absolute differences of means. Delete one sample at a time and recalculate. Inspect a fixed set of 24 targets including oxidative stress, fiber and reference genes. All permutation P values are exploratory and unadjusted. No technical replicates were inferred.

[Context checks](contexts.py) condition on sex totals within diagnosis. Report directional, doubled smaller-tail and absolute-difference tests, including one centered on the restricted permutation distribution. The three aging comparisons use log₂(normalized counts + .5) and log₂(CPM + .5). Data with many zeros provide weak checks. [Count models](counts.py) compare arithmetic and geometric means, size factors from genes positive in every sample, and negative binomial models with the case indicator alone or also sex and age. The ten-sample model has limited covariate support. Use the source paper’s model for its reported results. Age and anatomical site cannot be fully isolated.
