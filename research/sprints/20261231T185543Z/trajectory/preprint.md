# What changed on retrieving the full preprint

**Evidence update, 31 December 2026, 21:33 UTC.** We recovered [Devine et al.](https://doi.org/10.1101/2025.09.17.674754) in the [Europe PMC preprint archive](https://ftp.ebi.ac.uk/pub/databases/pmc/preprints/), record [PPR1085645](https://europepmc.org/article/PPR/PPR1085645), manuscript EMS208948. The [first analysis](https://github.com/magruder-tools/sbma-open-research/blob/eb9f524d93dc6e7c858bf5232c897d0fe0a2cc75/research/sprints/20261231T185543Z/trajectory/README.md) used the abstract and public release only. [Extraction and count checks](preprint.py) · [Paper-to-file comparison](results/manuscript_counts.csv)

## Clarifications

- The treated day-28 contrast is described as SBMA versus control. Both totals agree exactly with the deposited CSV, **1,923 higher and 1,476 lower**. All 15 of 17 [named examples](results/human_sign_check.csv) found in the file have positive estimates. These were genes singled out in a pathway or regulon context. They corroborate the intended sign, without independently authenticating a sample map or proving pathway activation.
- DHT exposure in the text begins at day 21. The untreated day-28 comparison has 477 reported genes, 246 higher and 231 lower. Its file remains missing from the public E-MTAB file list at the time of the audit. No DHT interaction can be estimated from differences in list length.
- The manuscript specifies the mouse alignment genome GRCm38. The mouse submission's reference to a human genome in a protocol field is inconsistent with this description. We defer to the manuscript for the intended reference. The manuscript describes DESeq2 and ZINB-WaVE. We did not find the precise full and reduced models and contrast commands that would reconcile the [shared eight-degree-of-freedom statistics](README.md) with individual age comparisons.
- The manuscript reports **9,817** genes between AR100 and AR20 at 12 months, the exact row count of that file. For 3 months it reports 9,805 against 9,818 rows in the release. The stated 18-month count of 1,806 agrees with the number of valid stable IDs in the 1,817-row file. There are 81 placeholder rows at 12 months. These differences preclude assuming that every result table equals the particular CSV download.
- Days 14 and 21 have the stated total row counts but only 20/22 and 360/395 meet adjusted p < 0.05 in the deposited tables. The day-21 positive and negative counts differ by one from the manuscript. Different data versions, export choices or analysis settings are possible. The sample map and original fit remain more informative than speculation about cause.

## What remains open

The primary manuscript compares homologous genes and enriched pathways. Table 1 places 22 hits in a spliceosome pathway of 132 among 1,125 reportedly shared genes. An overlap test of this type does not require two individual coefficients to point in the same direction. Nor is a change in a splicing gene equivalent to altered exon usage. These distinctions motivate a [separate directional comparison](pathway-plan.md).

The supplementary workbook named in the XML could not be checked through the available endpoints. The counts here are compared with the article text and public E-MTAB data only. No conclusion depends on guessing the workbook's contents.

## Retrieval

The [bulk file](https://ftp.ebi.ac.uk/pub/databases/pmc/preprints/PPR1081898_PPR1343875.xml.gz) can change with archival updates. Running `python3 preprint.py INPUT REPLAY` extracts the one CC BY 4.0 XML record into the E-MTAB input directory, verifies its exact SHA-256 and DOI, then checks the manually transcribed counts against named results paragraphs. A checksum mismatch halts replay. The paper is a preprint. Its authors are Helen Devine, Martha J Roberts, Oliver J Ziff, Michael G Hanna, Linda Greensmith, Rickie Patani and Bilal Malik. Its interpretation and our secondary analyses should be evaluated separately.
