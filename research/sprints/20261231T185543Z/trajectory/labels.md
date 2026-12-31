# A sample key would prevent a sign reversal in public reuse

**31 December 2026 · Data quality note** · [Pre-analysis record](plan.md) · [Code](metadata.py) · [Counts](results/archive_checks.csv) · [Full cross-tabulation](results/group_crosswalk.csv) · [File manifest](sources.tsv)

Researchers studying motor neuron development in SBMA can use two unusually valuable time series linked to [Devine et al.](https://doi.org/10.1101/2025.09.17.674754). **Before fitting a disease contrast to the raw data, obtain the sample key used in the analysis.** Two public fields assign all 24 human day 7, 14 and 21 libraries to opposite groups. In mice, a common automated import would leave no within-age genotype comparison at all. These are properties of the deposited metadata as accessed. We cannot tell which key the investigators used and make no inference about their analysis from this discrepancy.

## Human motor neurons

In [E-MTAB-15765](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15765), the description contains a day and an explicit control or SBMA label. The factor, genotype characteristic and [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJEB100995) sample genotype agree with each other. The table counts libraries once, not once per paired-end file.

| Stage in description | Control / SBMA by description | Wild type / SBMA by genotype | Agreements |
|---|---:|---:|---:|
| iPSC | 4 / 3 | 7 / 0 | 4 / 7 |
| Day 7 | 4 / 4 | 4 / 4 | **0 / 8** |
| Day 14 | 4 / 4 | 4 / 4 | **0 / 8** |
| Day 21 | 4 / 4 | 4 / 4 | **0 / 8** |
| Day 28, T | 4 / 4 | 8 / 0 | 4 / 8 |
| Day 28, no T | 5 / 4 | 9 / 0 | 5 / 9 |

An ordinary difference in group means at any of the three middle stages has exactly opposite signs under the two label choices, except for a zero difference. This holds for any measured value. A check of sample counts alone would miss the problem. At iPSC and at both day-28 conditions, the genotype field permits no within-stage disease contrast. A stage-adjusted additive model can still be full rank because the three middle stages contain both groups. Full rank alone would miss the problem too.

- A separate merged file describes all 48 runs as SBMA and iPSC, with 48 distinct replicate numbers. The 96 R1 and R2 filenames and their recorded checksums match the submitted files in ENA. Those values identify the same digital files. They cannot establish whose cells went into a library.
- All 48 description days agree with the broad stage field. There are 47 distinct descriptions. The iPSC block has three SBMA entries and the day-28 no-T block repeats a control label. A simple global label swap cannot repair this. The SDRF growth field says DHT treatment for 39 runs, including earlier days, and no treatment for nine. Exposure timing needs confirmation.
- The public file list contains five processed comparison tables. Their MD5 checksums match the study's list. That list also names **ProcessedData_d28.csv**, absent from both the [BioStudies file catalog](https://www.ebi.ac.uk/biostudies/api/v1/studies/E-MTAB-15765) and [file directory](https://ftp.ebi.ac.uk/pub/databases/biostudies/E-MTAB-/765/E-MTAB-15765/Files/) checked here. The SDRF references the d28T file twice. This does not resolve the untreated comparison.

## Mouse laser capture

In [E-MTAB-15768](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15768), the genotype fields and [ENA](https://www.ebi.ac.uk/ena/browser/view/PRJEB101001) agree for all 36 runs. Filename tokens describe four of each genotype at each age. All 33 nonblank individual fields agree with the filename group after removing spaces, and 32 agree on group **and** age. Those fields are group labels and need not be independent sources.

| Age | WT / AR20 / AR100 by filename | WT / AR20 / AR100 by genotype |
|---|---:|---:|
| 3 months | 4 / 4 / 4 | 12 / 0 / 0 |
| 12 months | 4 / 4 / 4 | 0 / 12 / 0 |
| 18 months | 4 / 4 / 4 | 0 / 0 / 12 |

The factor-based matrix for age plus genotype has rank **3 of 5**. Only 3 of 9 age-by-genotype cells exist. An analysis using that genotype alone could mistake an age difference for a genotype difference. The filename design has rank 5 of 5 with all 9 cells. A balanced pattern is a useful clue to the intended design, but it cannot authenticate animal identities.

## Verification and what would resolve this

The [audit](metadata.py) collapses two mates per run only after verifying that just the three file fields differ. It reconciles source, sample, experiment, run, submitted filenames and sets of archive FASTQ paths for 84 runs and 168 files. It then compares the sample XML with the relationship file. ENA carries forward submitted fields, so agreement is a propagation check. No reads were downloaded, no checksum of the raw reads was recomputed and no identity was inferred from expression. The [frozen counts](results/archive_checks.csv) refer to the version retrieved on 31 December 2026. Later updates may resolve this.

**Clarification request, unsent.** Could the authors or archive provide the de-identified run-to-group key used for the analysis, including stable coded donor or animal groups, stage, treatment timing, replicate type and exclusions? Please specify the numerator and denominator for each released coefficient, the test associated with each p-value and the selection criteria for each table. A complete count matrix with the same coded key, or the complete contrast tables including day 28 without T, would allow independent checks without personal identifiers.

Until then, we keep the released estimates in their file orientation, hold off on raw disease comparisons and treat an unlisted gene as unreported.
