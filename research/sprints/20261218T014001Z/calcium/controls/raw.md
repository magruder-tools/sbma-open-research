# A mouse muscle RNA difference survives a direct sequence check

**P63n · AI-assisted preliminary analysis · 18 December 2026, 19:45–20:12 UTC**  
[Why Uchl1 was selected](strain.md) · [Earlier assembly and normalization checks](README.md) · [Raw archive](https://www.ebi.ac.uk/ena/browser/view/PRJNA1065865)

The large *Uchl1* contrast between two groups of denervated gastrocnemius muscles survives removing the disputed genome coordinates, the investigators’ normalization and hundreds of potentially strain-specific sequence windows. **The deposited headers also separate the groups perfectly.** This is evidence for a difference in RNA recovered from these mouse samples. Its origin is still open.

### What was tested

[**GSE253469**](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253469) includes C57BL/6 and BALB/c, with three libraries per strain and side, two weeks after a right sciatic lesion. We predicted a technical split and a persisting right-side *Uchl1* excess after comparing equal numbers of reads using only exact sequences present in both references. This follow-up was prompted by the unusually high rank of this gene in P63l–m. It reuses the **same experiment**.

Match GSM8021180–GSM8021191 to ENA by library name, study sample title and experiment accession. The corresponding runs go **down** from SRR27598302 to SRR27598291. All 12 report 50 bases per single read on BGISEQ-500, with 23.55 to 23.80 million reads per library. We took the first 400,000 records in each compressed FASTQ, about 1.7% of each file by record count. That gives 1.2 million records per group. These are consecutive prefixes. They need not represent a random sample.

### Two technical identifiers, two groups

| Header prefix before column and row | Libraries with this prefix | Records checked | All 50 bases ≥Q20, across libraries |
|---|---:|---:|---:|
| V350051230L2 | 6 of 6 C57BL/6, no BALB/c | 2,400,000 | 48.77–51.37% |
| V350049165L4 | 6 of 6 BALB/c, no C57BL/6 | 2,400,000 | 58.20–63.60% |

There were no exceptions in these prefixes. The first 100,000 records had shown a larger quality gap, especially for C57BL/6. These identifiers indicate technical grouping. The metadata used here do not establish exactly which steps differed. A side-independent multiplicative artifact could cancel in a comparison of log changes without offsets. Preparation, cell mixture, position in the file and gene-specific effects that differ by side need not cancel.

### A second way of measuring the difference

We counted reads containing an exact 31- or 41-base match shared between [GRCm38](https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/cdna/) and [BALB/cJ](https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus_balbcj/cdna/) cDNAs in Ensembl release 102. We excluded matches seen under other symbols in either reference. *Uchl1* retained 2,974 and 2,916 strings respectively, including both orientations. These are annotation-specific tests. The strain label does not establish a BALB/cJ substrain. The references cannot exclude every genomic, antisense or unannotated source.

| Denervated side, *Uchl1* | C57BL/6 | BALB/c | C57BL/6 higher across library comparisons |
|---|---:|---:|---:|
| 31 bases, any quality | 285 | 17 | 9 of 9 |
| 31 bases, matched segment ≥Q20 throughout | 204 | 16 | 9 of 9 |
| Same, first half of each prefix | 99 | 10 | 9 of 9 |
| Same, second half | 105 | 6 | 9 of 9 |
| Same, count a 50-base sequence once per library | 161 | 16 | 9 of 9 |
| 41 bases, any quality | 260 | 15 | 9 of 9 |
| 41 bases, matched segment ≥Q20 throughout | 172 | 15 | 9 of 9 |
| Same, count a 50-base sequence once per library | 137 | 15 | 9 of 9 |

Phred+33 assumed. Exact 50-base duplicates may reflect distinct molecules. With three libraries per group, the nine orders share observations. The intact-side totals were **0 vs 3** with either length. These prefixes are inadequate for a credible estimate of the strain difference there. The whole-library [tables](strain.md) remain the better comparison for baseline.

In the right-side 31-base comparison, *Chrng* gave 269 vs 184, *Myog* 247 vs 206, *Ankrd1* 1,227 vs 420, *Eda2r* 175 vs 143, *Sln* 3,302 vs 4,658 and *Myh7* 207 vs 909. Both libraries and references thus admit strong contrasts in either direction. Of 24 targets, 22 had eligible matches. *Uchl1os* and *Gapdh* could not be tested by this rule, and *Cd68* failed the independent table filter. Of 21 comparable genes, **20 agreed in direction** with right-side table contrasts (Spearman ρ=.892 for shifted log ratios). The exception was *Pln* with only 2 vs 0 reads. Requiring Q20 also reversed the near-zero *Gadd45a* difference. The intact-side test had 14 agreements, two ties and five disagreements. *Uchl1* ranked first for the right-side difference with both lengths and all five counting rules.

**Impact 5/10.** High confidence in the technical split and direction within these files. Low confidence about the reason. Before treating *Uchl1* as a quantitative indicator of nerve loss or genetic response in an SBMA study, compare matched muscle regions in a design with each group represented in each preparation and sequencing batch, and measure denervation severity separately. A full-file reanalysis could test order effects, but could never break this confounding if the technical separation holds throughout.

### Reproduction

Python 3.12 with pandas, NumPy, SciPy, requests and pyahocorasick 2.2.0. Run from this directory. Budget about 700 MB for the new cache including resumable range downloads. Earlier P63 track files are optional. The source files and compressed **prefixes** are checked against SHA-256. ENA also provides full-file MD5s, which we did not test. Rerun after temporary archive errors. If the prefix digest changes, check for regenerated files before reuse.

```sh
set -e
python -B reads.py inputs raw_results --fetch
python -B direct.py inputs raw_results
python -B agreement.py inputs raw_results
```

[Header join, eligibility and read counts](reads.py) · [Independent direct lookup](direct.py) · [Table comparison](agreement.py) · [GEO key and table checks](tracks.py).

The main count uses a multiple-pattern search. Each read counts at most once and reads assigned to conflicting targets are dropped. A separate bytes-based scan with explicit offsets and independent library ordering reproduced all 40 *Uchl1* group totals. The main scan was repeated and 440 gene, side, length and rule combinations agreed on totals, ranges and between-library orders. In the code C and B denote the two strain labels above, L the contralateral side and R the lesion side. Raw comparisons use log₂((total₁ + .5)/(total₂ + .5)). Table comparisons use differences of mean log₂(abundance + .5). These scales are for sign and rank checks.
