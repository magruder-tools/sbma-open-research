# EDA2R, muscle RNA and human biomarker checks

17 December 2026 · Exploratory working supplement to [SBMA Open Research](../README.md). These eight project notes and the BP-02 extension are separate from the 57 IDs in the v0.4.0 snapshot. They have not received independent scientific review. All numerical extensions are AI-assisted reanalyses of public data. No clinical use or change in treatment is proposed.

**Priority for replication.** Blood EDA2R was higher in SBMA in both discovery cohorts. Its association with creatinine within SBMA went in opposite directions. Could the study team compare one baseline visit per person at each site, then distinguish changes within participants from differences between participants at UCL?

| Within-SBMA association | NIH | UCL |
| --- | ---: | ---: |
| EDA2R and creatinine, reported r | −0.721 | +0.718 |
| Reported nominal P | 0.00243 | 0.00306 |
| P adjusted here across 40 creatinine comparisons per site | 0.00748 | 0.12243 |
| RGMA and creatinine, reported r | +0.823 | −0.029 |

The [source workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) and [Figure 4](https://insight.jci.org/articles/view/176383) agree on direction. These are two views of one study. The P values do not test the difference between sites. Thirty of 40 signs differed for creatinine, 9 of 13 when both magnitudes were at least 0.20. All 40 directions agreed for creatine kinase, although 38 positive signs at each site make high agreement easier. Of 800 UCL protein–trait entries, 65 had opposite signs for r and t, all with reported P ≥ 0.05. Confirm how visits, covariates and the two statistics were handled before interpreting the pattern.

[Methods and assumptions](METHODS.md) · [Source files and hashes](SOURCES.csv) · [Computed tables](results/) · [Machine-readable working notes](working_notes.json)

## Blood biomarkers

### BP-10 · EDA2R and creatinine point in opposite directions across cohorts

Blood EDA2R was higher in SBMA than in controls in both cohorts. Within SBMA, its reported correlation with creatinine was −0.721 at NIH and +0.718 at UCL. This was the largest shift among 40 proteins. Thirty creatinine associations switched signs. The two EDA2R P values adjusted across 40 comparisons were 0.0075 and 0.122. The cohorts may differ in visits, composition and modeling.

**Next check.** Compare one baseline visit per person, then separate differences between participants from changes within participants.

[Tebbenkamp et al. • Figures 2, 4 and 5](https://insight.jci.org/articles/view/176383) · [Tebbenkamp • supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx)

### BP-11 · Does starting S1P track later functional decline?

In 21 people, the approximate correlation of initial S1P with three-year ALSFRS-R change lies between −0.048 and +0.085 under a ±5 ng/mL plot-reading assumption. The percentage change differed between outcome-defined groups. The bounds require the same people and scales in all four panels and correct score readings. They describe this sample only.

**Next check.** Check continuous changes against baseline S1P and absolute S1P change on the original paired observations.

[Jung et al. • Table 2 and Figure 5A](https://pmc.ncbi.nlm.nih.gov/articles/PMC13161591/) · [Jung • Figure S3A](https://pmc-oa-opendata.s3.amazonaws.com/PMC13161591.1/jcn-22-327-s003.pdf)

### BP-02 · What would resolve the RGMA question?

The absolute reported correlation of blood RGMA with thigh muscle fat on MRI is 0.80345. Ask for the number above the detection limit among imaging participants and the ordinary in-sample R² for thigh fat on creatine kinase and creatinine. If that R² is less than 0.6455, adding RGMA must increase fit and its adjusted association remains inverse under the [linear model assumptions](METHODS.md#7-shorter-route-to-bp-02). With a hypothetical R² of 0.60 the minimum improvement is 4.55 percentage points. The actual two-lab R² and usable detection count remain unknown.

A shortcut based on the imaging subset's CK–creatinine correlation also works under stronger figure-reading assumptions. Use the full fit and influence analysis if available. The [NIH imaging protocol](https://clinicaltrials.gov/study/NCT04944940) was already listed in the source article. Verify participant, visit and specimen overlap before claiming independent validation.

## Muscle biology

### ME-10 · Fn14 as a comparison for Eda2r

Of 92 mouse plasma proteins, 67 matched the 52-week RNA table. Eda2r and Fn14 passed an exploratory screen that also required higher muscle RNA in two other disease models. Both survival P values became 0.073 after adjustment across 92 tests. Human Fn14 evidence was stronger at NIH than UCL.

**Next check.** Compare both receptors in independent, tissue-matched datasets with measures of muscle injury.

[Tebbenkamp et al. • Figures 2, 4 and 5](https://insight.jci.org/articles/view/176383) · [Tebbenkamp • supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx) · [Kuo et al. • methods and supplements](https://insight.jci.org/articles/view/203215) · [Kuo • Table S7](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt7.xlsx) · [Fn14 and denervation](https://pubmed.ncbi.nlm.nih.gov/20308426/)

### ME-11 · Lower Eda drives the late RNA contrast

In 52-week mutant mice, total Eda was 0.566× after AR lowering versus vehicle. Eda2r was 1.104× with adjusted P = 0.516. The Eda2r/Eda RNA ratio rose 1.97×, mainly because Eda fell. Four animals per group. Denervation and unloading also increased the ratio. Two affected human lines responded in opposite directions to a different drug.

**Next check.** Check cell composition and separately measured ligand forms before inferring receptor activity.

[Kuo • Table S4](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt4.xlsx) · [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) · [GSE297069](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297069) · [GSE217928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217928) · [GSE240814](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240814)

### ME-12 · An AR100Q test challenges a proposed distinction

In two-month AR100Q quadriceps the Eda2r/Fn14 ratio rose 2.20× versus wild type. A twofold shift can occur in this SBMA model as well as after loss of nerve supply. Omitting one library gave 1.64–3.11×. Of nine Eda translations in Ensembl 102, none exactly matched curated A2. This does not establish absence of A2 in tissue.

**Next check.** Confirm the transcript reference, isoform-specific support and age-matched replication.

[GSE221480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480) · [Marchioretti et al.](https://pubmed.ncbi.nlm.nih.gov/36746942/) · [Mouse Eda • O54693](https://www.uniprot.org/uniprotkb/O54693/entry) · [Receptor selectivity](https://pubmed.ncbi.nlm.nih.gov/11039935/) · [Ehmsen et al. • paired denervation](https://doi.org/10.1038/s41597-019-0185-4)

### ME-13 · Where Eda2r is detected in mouse muscle

Published cluster frequencies and rounded detection fractions place 55.2–55.6% of Eda2r-positive nuclei outside the 113Q-myo and myotendinous junction groups, assuming each group was compared with its complement. Pooled positive nuclei do not measure total RNA or prove a cellular origin. There is no treated group in these matrices.

**Next check.** Confirm denominators and obtain per-mouse cluster counts and detection rates.

[Kuo et al. • methods and supplements](https://insight.jci.org/articles/view/203215) · [Kuo • Table S2](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt2.xlsx) · [Kuo • Table S3](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt3.xlsx) · [GSE305396](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396)

## Data questions

### QA-05 · The deposited nucleus counts need reconciliation

Two matrix readers counted 36,007 columns. At most 27,033 meet the stated mitochondrial cutoff, 183 fewer than the reported 27,216. Mutant Eda2r remained higher across all five filter settings. The paper used HDF5 and GEO provides text matrices. Different upstream versions or feature lists may explain the difference.

**Next check.** Confirm the source files, retained barcodes and counts at each filter.

[GSE305396](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396) · [Kuo et al. • methods and supplements](https://insight.jci.org/articles/view/203215) · [Kuo • Table S1](https://df6sxcketz7bb.cloudfront.net/manuscripts/203000/203215/jci.insight.203215.sdt1.xlsx)

### QA-06 · Two mouse study descriptions conflict with sample labels

For GSE221480, two-month records and archive names indicate three mutants and four controls, reversing the summary. For GSE305395, the design assigns treatment to mutants despite recurring wild-type protocol text. The analysis follows the individual records. These differences do not establish sample swaps.

**Next check.** Ask the data submitters to confirm the final design matrices.

[GSE221480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480) · [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) · [Kuo et al. • methods and supplements](https://insight.jci.org/articles/view/203215)
### Precision and interpretation

- The [Figure 5 caption](https://insight.jci.org/articles/view/176383) gives P = 0.003 for Eda2r survival. Use 0.003958 from the workbook, consistent with its Z statistic. Among 92 tests the adjusted P values are 0.073 for Eda2r and Fn14 and 0.122 for Rgma. Only Il10 passes 0.05 in this family, without a parallel case–control difference. The narrower two-protein sensitivity analysis requires independent justification.
- The [earlier Eda2r-directed preprint](https://doi.org/10.64898/2026.09.29.755413) and the later-age AR-directed comparison address different interventions. The [additional dataset check](followup_plan.md) challenged an exploratory expectation about distinguishing denervation from an SBMA mouse model. The threshold was informal.
- The [human AR reference model](https://alphafold.ebi.ac.uk/entry/P10275), version 6, has a 23-glutamine segment and 58.2% very-low-confidence residues across the protein. It cannot resolve the behavior of expanded AR. [RGMA](https://www.proteinatlas.org/RGMA) and [EDA2R](https://www.proteinatlas.org/EDA2R) tissue annotations do not identify where circulating protein originated. No new structure prediction or AlphaGenome inference was run.
- The [earlier AJ201 study](https://clinicaltrials.gov/study/NCT05517603) used a safety endpoint. [ROMA-KD](https://clinicaltrials.gov/study/NCT07968662) lists a week-52 functional change and planned enrollment of 200 at this review. [PIONEER KD](https://clinicaltrials.gov/study/NCT06411912) includes a distinct MRI outcome. None of these registry observations establishes efficacy or validates the proposed biomarkers.

## Reproduce

Use Python 3.12 with assertions enabled in this directory. Run the first command if the dependencies are needed. The second command recalculates the S1P and RGMA bounds from aggregate summaries, without network access. The third command runs the complete comparison against all deposited result tables with separately acquired source files.

    python -m pip install -r requirements.txt
    python replay.py
    python replay.py /absolute/path/to/source-files

Acquire the unmodified files listed in [SOURCES.csv](SOURCES.csv) under their local filenames, decompressing only the three family SOFT files. The three UniProt inputs use FASTA format. The source replay checks file hashes and exact peptide matches. If an input has changed, confirm its provenance before proceeding. Figure readings remain manual inputs and require independent review against the original PDFs. The two matrix readers audit counts without recreating the original clusters, doublet calls or differential expression models.

The scripts run in a temporary directory. Public outputs contain aggregate findings, with no participant-level plot transcription, correspondence or copies of source workbooks. Reproduction checks the arithmetic and file identity. It cannot determine if the model choices are biologically appropriate. Source materials remain subject to their respective terms. See the [project reuse policy](../../LICENSE.md).
