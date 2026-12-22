# Which muscle changes look like a recovery?

**X02 · 18 December 2026 UTC · AI-assisted, preliminary mouse study.** [Cell comparison](cells.md) · [First prediction](forecast.md) · [Analysis plan](plan.md) · [Scale and transfer checks](robustness.md) · [Study audit](../muscle/M05.md) · [Two-workbook check](../muscle/M06.md)

**Use a verified control group before reusing this recovery list.** A simpler test than the published definition asks whether a gene changes in the claimed disease direction and then moves any distance toward the comparison baseline. Among 284 evaluable genes called totally rescued, **273** pass with the study’s own reference. Only **17** pass with both external comparison groups. Changing only the reference reverses the visual story for most of these genes.

## What changed when the benchmark changed?

We kept the same labeled mouse RNA groups throughout. D is AR100Q saline, T is AR100Q treated and W is the reported wild type. The test requires the sign of D minus baseline to match the sign in the paper and the absolute distance of T from baseline to be strictly smaller than that of D. For the joint test both conditions must hold for each external baseline. A pass is a directional observation, not evidence of a statistically significant rescue.

| Baseline | Reported disease direction | Both conditions | Median absolute distance, D | Median absolute distance, T |
|---|---:|---:|---:|---:|
| Original W, 4 libraries | 284/284 | **273/284** | 1.92 | 0.40 |
| External male vehicle quadriceps, 6 | 135/284 | **49/284** | 0.35 | 1.68 |
| External two-month WT quadriceps, 4 | 166/284 | **36/284** | 0.23 | 1.63 |
| Both external groups separately | 98/284 | **17/284** | — | — |

**03:06:17 UTC.** Distances are on a log₂(mean CPM + 0.5) scale. CPM means counts per million shared-gene counts in each library. Of 285 total recoveries one ID, ENSMUSG00000073610, is absent from both external tables. Six of 284 have at least a one-unit initial displacement and subsequently improve using both controls. Five also finish within one unit on both comparisons. The one-unit criterion represents a twofold change after adding the offset. It is a descriptive threshold, not the authors’ significance rule.

Among all evaluable total **and** partial recoveries, 662/673 pass against W, 131 against vehicle, 102 against two-month WT and 56 against both. The original list was selected on related contrasts. The high pass rate against W is expected. This test does not recount the nine opposite-extreme classifications in [M05b](../muscle/M05.md).

**A concrete example.** For Cdc45, the first entry on the rescue sheet, D and T are 4.72 and 1.83 log₂ units below W. They are 0.42 below and 2.46 above the external vehicle value. They are 0.41 and 3.29 above the two-month WT value. These are exactly the same D and T libraries. [Derived distances](results/gene_distances.csv) · [Summary](results/sensitivity.csv)

## How easily can a technical choice reproduce the discrepancy?

**03:10 UTC.** The contrast survives changing the normalization, the distance scale and the set of eligible genes.

| Method for the 284 total entries | Pass using W | Pass using both external groups |
|---|---:|---:|
| Log₂ of mean CPM + 0.5 inside the log | 273 | 17 |
| Offset 0.05 | 275 | 13 |
| Offset 2 | 271 | 20 |
| Median ratios | 277 | 14 |
| Exclude 100 largest genes from denominator per library | 275 | 15 |
| Average log₂ values after adding 0.5 to each library | 270 | 18 |
| Linear CPM | 273 | 26 |
| Within-group gene percentile | 265 | 14 |

* Across the 22 leave-one-library-out runs using the primary method, 267–274 pass with W and 10–23 with both external groups. Genes move together. No tests treat them as independent animals. [Omission checks](results/omit_one.csv)
* Requiring at least 1 mean CPM in **each** of D, T, external vehicle and two-month WT leaves 2/102 joint passes. With at least 5 CPM the result is 1/69. These post hoc cutoffs can remove genes specifically because of differential expression. Do not take the surviving names as validated targets.
* Seven further single references give 44/284 at one month, 52/284 in female vehicle, 47/283 and 52/279 in two related experiments, and 62, 68 and 71 of 284 in the 5-, 26- and 52-week groups of a knock-in series. Muscle, strain, age and platform differ. The metadata ambiguities of GSE185977 are discussed in [M05a](../muscle/M05.md).
* **Calibration.** The external WT profiles differ by 0.31 log₂ units at the median among the 284. When a real two-month WT is held out and male vehicle is used instead, 234/283 nonzero matched mutant contrasts retain their sign. Among those with a matched absolute change greater than one log₂ unit, 102/104 keep it. This helps establish transfer of large directions, while illustrating the risk with smaller effects. It does not establish the accuracy of an external rescue estimate. [Reference errors](results/calibration.csv) · [Transfer checks](results/transfer.csv)

## How do genes off the list behave?

**Added 21 December 2026, AI-assisted and post hoc.** The comparison above had no background rate. We asked how many genes end up farther from the reference after nominal treatment, for genes on and off the published list. This uses one outside reference, male vehicle quadriceps, and does not repeat the two-month comparison.

| Genes with at least 5 CPM in any library | n | Farther from original W | Farther from male vehicle |
|---|---:|---:|---:|
| Total and partial rescues | 507 | 2.0% | **87.6%** |
| Off the list, matched on expression in D and male vehicle | 3,147 | 37.0% | **73.7%** |
| Off the list, all | 13,336 | 35.4% | **80.6%** |

* **What it adds.** The nominal treated libraries sit farther than the saline libraries from outside muscle across most expressed genes. The loss of apparent recovery is therefore largely a broad difference between groups, somewhat stronger among listed genes.
* **What stays the same.** The listed genes still show no preferential recovery toward outside muscle. The counts of 273, 49, 36 and 17 are unchanged.
* **What it cannot separate.** Treatment, tissue composition, sample identity and batch could each produce a broad shift. Genes move together, so these percentages carry no P values. Do not read them as evidence of harm from treatment.

Without the 5 CPM filter, 543 of 673 listed genes (80.7%) are farther from male vehicle. [All results](results/background.csv) · [Code](background.py)

## Sources and verification

* [Prakasam et al. Fig. 7](https://doi.org/10.1038/s41467-023-36186-9), [Supplementary Data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/41467_2023_36186_MOESM4_ESM.xlsx) sheets 1 and 3 for fold changes and sheet 4 for the original classification. [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) raw matrix, first 4, next 3 and last 5 columns according to the published contrast and deposition order. The label caveat is central to the interpretation.
* [GSE202787](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202787) male vehicle, samples M1, M3, M5, M7, M9 and M11. Five HTSeq summary rows excluded. [GSE221480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480) two-month WT samples GSM6873869–72 in the GEO sample titles. The series prose and [Fig. 2a](https://doi.org/10.1038/s41467-023-36185-w) give different arm totals. [M06](../muscle/M06-methods.md) checks the assignment. Grouped Salmon NumReads using Ensembl mouse release 102 transcripts. All 140,992 IDs map in each of 15 libraries. [Mapping](results/mapping.csv)
* [GSE166655](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166655), [GSE185977](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185977), [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) add other labeled WT groups. Every comparison uses an intersected ID set and recalculates library totals. The primary comparison uses 52,729 genes, including zeros. Median ratios use genes positive in every library in the comparison, divided by the geometric mean per gene. Adjusted counts share a median library sum of one million.
* Inputs inspected directly. For calibration the primary group set is augmented by the matched mutants, female controls and younger animals. In transfer.csv, genome denotes genes with at least 1 CPM in both external references on the relevant scale. All tables are descriptive. The 03:13 UTC independent parsing check used exon records, column headers, archive filenames and direct openpyxl rows instead of pandas tables (same underlying workbook library). It reproduced all 12 pass counts. This is a software check on the same mouse data.

**Rerun.** Python 3.11+ with NumPy, pandas and openpyxl. Run from this directory. The first command retrieves and verifies [public inputs](inputs.csv) by SHA-256. A changed GEO metadata hash requires source review. The second command uses the same local cache.

```sh
python3 -B baselines.py ../input-cache ../new-results
python3 -B second.py ../input-cache
python3 -B background.py ../input-cache ../new-results
```

**Current impact 6/10 for deciding whether to prioritize particular mouse genes.** High confidence in the sensitivity calculation, low in the reason for it. This supports the same decision as M05–06. Do not combine the three as separate replications. The best alternative explanation is that unrelated cross-study effects make both external baselines inadequate. Even a perfectly stable value cannot verify the nominal treatment contrast. **Potential 8/10** if a verified sample map and independently assayed matched material lead to a material change in target selection. Reconcile sample identity and reproduce the within-run effects before drawing any inference about functional or therapeutic benefit.
