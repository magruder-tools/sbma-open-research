# P60b,d · Reproducing the common-control check

AI-assisted public-data audit · 18 December 2026 UTC · [Interpretation and figure](README.md)

Use Python 3.12 with NumPy, pandas 2.2.3, SciPy and requests. The cross-check uses R 4.5.0, readxl 1.4.5, gzip and GNU tar. Run in this directory with separate writable input and result paths.

```bash
python ../muscle/acquire.py cache annot ar52
python challenge.py inputs cache results --fetch
python joint.py inputs cache results --fetch
python readcheck.py inputs results --fetch
Rscript audit.R inputs cache results
python plot.py results results/shared.svg
```

[challenge.py](challenge.py) and [joint.py](joint.py) check SHA-256 against the inspected GEO count archives and sample records. The GEO metadata are live. If a hash changes, compare library titles, time points, accessions, file keys and processing before revising the hash. The source archives, instrument coordinates, raw reads and per-library expression matrices are not redistributed.

## Controls and raw prefixes

Use [GSE222208](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222208) and [GSE245799](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245799), sample titles, treatment and extraction protocol fields and the two RAW tar archives. Check treatment labels in order before using filenames. Compare decompressed payloads directly and compute SHA-256 of each. Check 53,647 gene identifiers plus five summary entries in every file. Keep a single copy of each control in joint analyses.

[readcheck.py](readcheck.py) requests ENA run metadata by study ([PRJNA918601](https://www.ebi.ac.uk/ena/browser/view/PRJNA918601), [PRJNA1029991](https://www.ebi.ac.uk/ena/browser/view/PRJNA1029991)). Match the library name to GEO and cross-check the experiment accession. Fetch only bytes 0–1,048,575 from each of 24 compressed FASTQ mates, requesting HTTP 206 and verifying the range. These are intentional prefixes, unsuitable for ordinary whole-file decompression. For each mate compare 10,000 complete sequences and instrument coordinates in order. Check mate agreement at the same coordinates. Inspect the set intersection of coordinates and compare the lane identifier across all files. Output hashes permit rerun checks. Public archives can regenerate compressed FASTQs. The substantive comparison is at the sequence and instrument-coordinate level.

The sampled GSE222208 files had one distinct quality character and GSE245799 had four. This is compatible with differences in archived quality representation. It is not evidence that reads were independently generated. Conversely, matching only a lane could never establish that two libraries are the same. The combination of the two mate sequences, exact coordinates, library sizes and entire gene-count files is informative.

## Contrasts

1. Remove HTSeq summary fields before calculating CPM. Use the [M023 gene-name map](../muscle/data.csv), excluding unmatched and duplicated symbols. The study used GRCm39. This older symbol map is retained for cross-study comparability. The 46 main queried names also agree with the stable-ID gene annotation supplied in GSE305395. A second analysis drops the symbol filter altogether.
2. Compute log₂(CPM + 0.5) for every sample. Also compute log₂(count / size factor + 1) with median log ratios to geometric means over genes positive in all libraries. The four-library and ten-library fits use their own factors. The main focus was Nfkb2, Map3k14, Relb and Eda2r. Myomixer and atrophy-gene comparisons were motivated by observed responses and adjacent work. All queried names and comparison genes are in the scripts.
3. Use arithmetic means on log scale. For two treated pairs with averages A and B and controls C₁ and C₂, compare Pearson and Spearman correlations of (A − C) with (B − C), across genes. Use C = (C₁+C₂)/2, then each control separately. Next, use C₁ for A and C₂ for B and vice versa. Restrict to genes whose mean across the ten distinct libraries is ≥5 CPM. Repeat at ≥1 and ≥20 CPM. Check all six pairs of treated groups. These correlations compare patterns across genes. The design has only two recorded libraries per arm, and the number of independent source cultures is uncertain. No gene-level test establishes statistical independence of libraries.
4. Let H = (C₁−C₂)/2, X = A−C and Y = B−C. Average the two split covariances. The cross terms cancel exactly.

```text
[cov(X−H,Y+H) + cov(X+H,Y−H)] / 2 = cov(X,Y) − var(H)
```

At five CPM on the primary scale, var(H) is about 0.0074. Shared covariances for EDA-A2 paired with IL-6, LIF and OSM are 0.0064, 0.0083 and 0.0103. This is an exact algebraic sensitivity, not an unbiased estimator under arbitrary biology. The denominator for a correlation can change too. Dividing by the pooled variance after subtracting this term need not recover the true correlation. If the two controls differ biologically, that difference is in H.

5. [audit.R](audit.R) independently extracts the count tables, verifies control equality and compares 270 CPM covariance and correlation values with Python (maximum absolute discrepancy <5×10⁻¹⁰). Selecting genes by the eight treated libraries alone leaves 10,757 genes at five CPM. IL-6 vs EDA-A2 gives 0.490 and 0.446 with one common control vs 0.018 and −0.083 after splitting. Including genes without unique names leaves 10,776, with nearly identical results.

For an optional scale check, put the [GSE222208 normalized workbook](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE222nnn/GSE222208/suppl/GSE222208_Normalized_gene_counts.xlsx) in the inputs directory before running audit.R. SHA-256 `95843a9e9d35424f1e500bb9b250486709b57bc9bdf294b95df9a53790d07659`. A single multiplier per column aligns all 53,647 rows of the first sheet to the raw archive within 0.000000007. This checks the correspondence of the OSM workbooks and count archive. It cannot independently verify laboratory treatment assignment.

**Files.** `count_audit.csv`, `fastq_check.csv`, `paired_check.csv` audit the inputs. `sentinels.csv` covers the four EDA-A2 experiment samples. The `cpm_` and `median_` output families separate exploratory gene comparisons, all response-pair correlations and covariance decompositions. [plot.py](plot.py) draws the study summary using only the correlation outputs.
