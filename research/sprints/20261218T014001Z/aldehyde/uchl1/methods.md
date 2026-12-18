# P59d/g/h · Recovering and testing information in mouse cluster summaries

AI-assisted, exploratory · [Results](README.md) · [Study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13461168/) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396)

## Reproduce

Use Python 3.12, NumPy 2.5.5, pandas 2.2.3, SciPy 1.17.0, openpyxl 3.1.5 and threadpoolctl. Use R 4.5.0, limma 3.62.2, statmod 1.5.0 and readxl 1.4.5. Bash, tar, gzip, awk and a C++17 compiler are needed for the independent file check. Run in this directory with local scratch paths of your choice. The first four commands cover the paper tables. The last two use the GEO deposit. Run with assertions enabled.

```bash
python ../../muscle/acquire.py cache nuc1 nuc2 nuc3
python integer.py cache results
Rscript replay.R cache results
python bounds.py cache results
python sn_input.py inputs cache results --fetch
bash confirm.sh inputs results
```

Source SHA-256 values in [repeat_inputs.csv](../../muscle/repeat_inputs.csv) and [sn_input.py](sn_input.py). Use the version checked in this analysis. If the live GEO text changes, compare sample titles, genotype, tissue, keys and data hashes against the cited records before updating the metadata hash. No expression matrices, barcode lists or journal spreadsheets accompany this analysis. The scripts produce local CSVs.

## P59g · Six denominators

[Supplemental Table 1](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt1.xlsx), C2:C7 gives six sample sizes, totaling 27,216. [Supplemental Table 2](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt2.xlsx), `MyonucleiProportionalityTests` B2:D18 gives baseline fractions and arithmetic mean fractions by genotype. [integer.py](integer.py) uses only these inputs to infer counts. Its search does not use ratios, t statistics or significance. The idea was recorded before inspecting the allocations. Eight model variants are adaptations to test the reported statistics.

For each genotype with denominators n₁, n₂, n₃ and rounded mean m, let L be their least common multiple. Then the integer sum

```text
(L / n₁) x₁ + (L / n₂) x₂ + (L / n₃) x₃
```

must be between 3L(m − 0.0000000005) and 3L(m + 0.0000000005). The x values are cluster counts. For every possible sum in this interval, solve for x₁ modulo the common divisor of the second and third coefficients. Given x₁, solve the remaining two-variable equation modulo the reduced third coefficient. Enumerate all representatives between zero and their animal totals. Use rational arithmetic and include both endpoints.

The baseline fraction gives a unique total per cluster. Pair WT and mutant triples under that constraint. For Ckm-hi alone there were 14 and 33 candidate triples, but a single compatible pair. All 17 rows were individually unique before we checked the animal totals. Increasing the tolerance on the two means by factors 2 and 10 left 16 and 15 rows individually unique. With 100 times as much tolerance, Ckm-hi alone allows 2,807 pairs before the column constraints. Rounding the input to a displayed percentage would lose this leverage.

[replay.R](replay.R) independently reads Tables 1–2. For n nuclei, cluster count x and 17 groups, the default transformation is logit((x + 0.5)/(n + 8.5)). We inspected getTransformedProps, propeller and propeller.ttest in [speckle 1.4.0](https://bioconductor.org/packages/3.19/bioc/src/contrib/speckle_1.4.0.tar.gz) and verified its MD5 against the Bioconductor [package index](https://bioconductor.org/packages/3.19/bioc/src/contrib/PACKAGES.gz). We used the corresponding WT-minus-mutant contrast with limma robust empirical Bayes moderation and no abundance trend. All test statistics, P values and BH values reproduce at displayed precision. Largest absolute errors 4.01×10⁻⁹, 2.91×10⁻⁸ and 3.47×10⁻⁸. Seven alternative combinations of transformation, trend and robust fitting give maximum t discrepancies from .106 to 16.991. This verifies arithmetic and the interpretation of the summaries, without independently confirming cluster assignment or sample identity.

## P59h · Exact range of detection differences

[Supplemental Table 3](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt3.xlsx) sheets after Top25ClusterMarkers. Rely on the reported fractions in C:D as pooled detection inside a cluster and outside it, conditional on a common positive call and the same nuclei. Treat omitted clusters as unconstrained. Use each reported gene name once per cluster. The 13,764 rows cover 6,299 names. The calculations do not depend on a gene's P value.

[Bounds](bounds.py) extend the [M03 reconstruction](../../muscle/clusters.py). Form inclusive integer ranges [a,b] inside and [c,d] outside, using the printed value ±.0005. Enumerate compatible totals T. For fixed T, detections within that cluster must lie in [max(a,T−d), min(b,T−c)]. Collapse all unreported clusters into one free group. Discard any infeasible totals. There was at least one solution for every name.

For each animal a detection contributes a signed weight to mutant minus WT. Use one over the pooled genotype denominator, or one over three times the animal denominator. Fill each cluster's minimum count from the least costly animals, then use the remaining cheapest available slots up to the cluster maxima and T. Within each cluster swapping a more expensive slot for a cheaper one cannot raise the minimum. Once the minima are filled, all remaining admissible slots have only the global total constraint, so sorting suffices. Reverse for the maximum. These extrema are sharp for **one gene at a time under these constraints**. All genes need not achieve their worst cases simultaneously. Repeat with ±.001 for the panel. Verify results against 516 linear programs at all candidate totals for Eda2r, Sln, Uchl1, Map3k14, Ankrd1 and B2m. The continuous optima were integral.

## P59d · A separate input audit

[Public feature table and TAR](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305396/suppl/) · [GSM titles and processing](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396&targ=gsm&form=text&view=quick) · [Python reader](sn_input.py) · [C++ reader](count.cpp) · [Cross-check](confirm.sh)

GSM9170978–83 correspond to library suffixes 1, 2, 3, 6, 7 and 8. All six have one unique nonempty barcode per matrix column after ignoring 352 trailing blank lines in the second barcode file. The paper's single-nucleus methods specify minimum two cells per feature and a 10% ceiling on mitochondrial transcripts. Take the 13 symbols starting with `mt-` in 32,285 rows. Test the cutoff on integer unique molecular identifiers (UMIs) in each column. The following are **upper bounds** on what can pass. Other filters can only reduce them if the counts and feature set used for that fraction remain fixed.

| Group | Nonempty barcodes | Nuclei in Table 1 | Pass mitochondrial rule | Also allow 300–4,000 genes |
|---|---:|---:|---:|---:|
| WT 1 | 8,278 | 7,558 | 7,682 | 7,646 |
| WT 2 | 7,926 | 5,931 | 6,574 | 6,507 |
| WT 3 | 4,734 | 4,227 | 3,832 | 3,797 |
| AR113Q 1 | 6,036 | 1,836 | 1,908 | 1,889 |
| AR113Q 2 | 4,473 | 3,705 | 3,263 | 3,233 |
| AR113Q 3 | 4,560 | 3,959 | 3,770 | 3,714 |

Sum positive deficits, with no transfer of surplus nuclei between animals. The minimum over all 720 one-to-one library permutations is 1,026 for the mitochondrial rule alone, 1,147 with the broadest stated gene range. Retaining all features gives 1,024 and 1,146. Some samples also lack enough eligible low-depth columns to match the Table 1 medians. Exact thresholds, processing stage and available droplets could differ. Treat comparisons of the accessible matrices with inferred counts as checks of compatibility between processing routes.
