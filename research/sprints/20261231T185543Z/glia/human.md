# Human MID1 is higher across several RNA measures in a small public series

**Decision.** Retain MID1 as a replication priority. Ask first whether the difference persists in an independent set of donor lines at comparable stages of neuronal differentiation. The existing measurements support an RNA abundance difference more consistently than they support a different response to androgen. They cannot establish greater protein abundance, a cause of clinical disease or a treatment effect.

[Ogura et al., Supplementary Fig. 1b](https://doi.org/10.1038/s41419-022-05001-6) used published RNA sequencing of motor neuron cultures derived from human induced pluripotent stem cells. I recovered all 12 bar heights from [GSE138053](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138053). Every bar is within 0.064 transcripts per million (TPM) of the corresponding value, across three image thresholds. This links the figure to the RNA tables in [the 2021 source study](https://doi.org/10.1126/sciadv.abi6896). It does not add an independent human study.

## Three numbered controls, two recorded donor labels

The source paper describes three control lines and the GEO overview refers to three controls. In the individual GEO records, controls 2 and 3 carry the same donor label **and** the same line label (WTC11), with distinct sample IDs and biological replicate numbers. This holds in each condition. The six control BioSample records in the European Nucleotide Archive agree. These are mirrored records from the same submission. A repeated culture, related clones or an annotation error remain possible. Confirming the line and donor key with the investigators would resolve the discrepancy.

| Human cultures | Series samples | Sequencing runs | Line labels | Donor labels |
|---|---:|---:|---:|---:|
| SBMA, vehicle | 3 | 15 | 3 | 3 |
| SBMA, DHT | 3 | 15 | 3 | 3 |
| Control, vehicle | 3 | 15 | 2 | 2 |
| Control, DHT | 3 | 15 | 2 | 2 |

DHT is dihydrotestosterone. Each donor label appears under both conditions. Neither additional runs nor additional conditions contribute new people. The figure's other panel shows illustrative spinal cord staining for two cases and two controls. It is a distinct line of evidence with little information about variation. There is one SBMA postmortem donor in the deposited RNA series, with samples from different regions.

[Published and mirrored sample records](sources.tsv) · [Units and run linkage](results/ipsc_units.csv) · [Plot recovery](results/ipsc_figure.csv) · [Initial questions](human-plan.md)

## What happens to the size of the difference?

The following are ratios of arithmetic means, SBMA divided by control. The last column averages conditions within each line before taking the group ratio. Giving distinct donor labels equal weight first averages control entries 2 and 3 within each condition. The last two rows test whether either entry alone explains the result.

| How controls count | Vehicle | DHT | Both conditions |
|---|---:|---:|---:|
| All three as plotted | 2.26 | 1.73 | 1.98 |
| Two recorded donor labels | 2.38 | 1.84 | 2.10 |
| Only entries 1 and 2 | 2.72 | 2.28 | 2.50 |
| Only entries 1 and 3 | 2.12 | 1.54 | 1.81 |

The high vehicle measurement in one SBMA culture matters. With equal donor labels, omitting any one SBMA donor gives **1.53–2.48×** across conditions. Omitting one donor on each side gives **1.31–2.99×**. These are small-sample stress tests. Even perfect separation of three and two donors has only ten possible assignments of disease labels, and exchangeability of lines is uncertain. A precise population estimate would require more donors.

## The intronic reads were a clue to investigate, then a useful correction

One large MID1 measurement has a very high count of reads classed as intronic. That raised the possibility that the bar height reflected these reads. **The gene TPM formula rules that out for MID1.** The following calculation reproduces every one of 725,376 submitted values across 60,448 genes and 12 samples, with maximum absolute error below 0.000001 TPM.

1. If the deposited Exons field is positive, take Total exon reads. If the field is zero, take Total gene reads. The latter category includes many short noncoding RNA records. A zero in this field is a software annotation, not a claim about biological exon structure.
2. Divide by the deposited Exon length for that row.
3. Divide by the sum over all rows in the same library and multiply by one million.

MID1 has 28 in the Exons field. Its numerator uses the exon count alone. In every row, gene reads equal exon plus intron reads, separately for total and unique counts. Adding exon-junction reads again would double count. Intronic reads in entries with zero in the Exons field have a different interpretation. The intron-only depth check below restricts to positive-exon entries whose genomic span exceeds their exon length.

Three rows, RN7SL1, RN7SK and Metazoa_SRP_138, together account for **48.0–67.1% of total gene TPM**. That is a share of length-adjusted mass, not a fraction of sequenced reads. The denominator changes across libraries. Removing these three from the denominator brings the combined equal-donor MID1 ratio down from 2.10 to 1.90. An alternative median normalization gives 1.74. It is worth retaining uncertainty about magnitude.

[Question after looking at the rows](reads-plan.md) · [Initial formulas that failed](results/ipsc_tpm_check.csv) · [Recovered formula](results/ipsc_reconstruction.csv) · [Read identities](results/ipsc_read_identities.csv) · [Library diagnostics](results/ipsc_library_ranges.csv)

## Does evidence for mature RNA survive?

These comparisons use equal recorded donor weights, averaged across conditions. Each read class uses its corresponding library total. A different denominator changes units, so only the between-group ratios are compared. All assays here derive from the same libraries.

| Measure | SBMA / control | Omit one SBMA donor | Omit one from each side |
|---|---:|---:|---:|
| Deposited gene TPM | 2.10 | 1.53–2.48 | 1.31–2.99 |
| Sum of transcript TPM | 1.80 | 1.41–2.04 | 1.25–2.33 |
| Total exon reads per million exon reads | 1.81 | 1.47–2.11 | 1.20–2.71 |
| Total exon-junction reads per million junction reads | 1.72 | 1.43–1.98 | 1.17–2.56 |
| Intronic reads per million eligible intronic reads | 2.63 | 1.90–3.29 | 1.55–4.26 |
| Intronic / exonic ratio relative to library background | 1.41 | 1.27–1.55 | 1.27–1.56 |

Junction counts support a difference in spliced RNA. They do not identify a particular translated form. The relative intronic shift could reflect altered transcription, RNA processing, differences in underlying cell mixture, technical recovery or annotation. Nothing here establishes retention of a specific intron.

**Condition matters.** Compare DHT with vehicle in the same recorded line and then take geometric means of those ratios across donors. For exon-junction counts, the SBMA ratio is 1.15 and the control ratio 1.14. Their ratio is 1.01. The analogous interaction is 1.02 for exons and 0.90 for deposited TPM. Two of three SBMA labels show increases by each of these measures. This is weak support for an SBMA-specific RNA response to DHT. Androgen effects on localization, binding or protein levels could still matter.

[All normalization, grouping and omission results](results/ipsc_effects.csv) · [Within-line responses](results/ipsc_conditional.csv)

### How to reproduce the results

Use the [source manifest](sources.tsv) to obtain GSE138053 series metadata, the 24 named gene- and transcript-level expression files, PRJNA574351 run metadata, six control BioSample records and the 2022 supplemental document. Use the file names in the first column. ENA and GEO metadata may change. Check the version before comparing. The scripts validate the snapshots by hash. From this directory, with packages from [requirements.txt](requirements.txt), run

```sh
python3 ipsc_load.py INPUT CACHE OUT
python3 ipsc_counts.py INPUT CACHE OUT
```

INPUT contains the downloads, CACHE is a new local working directory and OUT contains only summary results. The loader checks the 12 distinct accessions, 60 runs, biological replicate labels, library totals and common identifiers. The image recheck uses seven ticks per panel and compares bars within condition and arm. In output tables, u and t are unique and total reads. g, e, j and i are gene, exon, exon-junction and intron. Class CPM divides by the corresponding count total. Gene CPM uses the total gene-read denominator for every class. Median correction divides by the median ratio to the across-library geometric mean among genes positive in all libraries, rescaled to geometric mean one. Reallocation counts in the tables are descriptive rank checks. They are not multiplicity-adjusted probabilities or independent donor tests.

[Data loader](ipsc_load.py) · [Numerical checks](ipsc_counts.py) · [Mouse observations from the older array](dates.md)
