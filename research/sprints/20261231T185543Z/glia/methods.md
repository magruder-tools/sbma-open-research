# From eight deposited matrices to the comparisons

[Main results](README.md) · [Study DOI](https://doi.org/10.1172/jci.insight.182123) · [GEO GSE248684](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248684) · [Author’s R sketch](https://github.com/madoka-iida/Iida-et-al.-2023/blob/6dcec0ff8b45bdb54a948b37ae344a17d58525e0/scRNA-seq_5.R)

## Sources and limits

The paper describes 10x single-nucleus mouse spinal cord RNA, Cell Ranger 5.0.1, mm10 and one pool of four animals per genotype and age. The public R sketch shows some steps for two groups and comments for others, uses H5 files, and omits final barcodes and part of the workflow. The GEO release has sparse feature matrices, feature dictionaries and barcodes. The design is a descriptive reanalysis of those matrices. There is no model for population differential expression. Neither an individual nucleus nor a division of a library is an independent replicate. The article’s own significance threshold selects the gene sets evaluated here.

## File and quality controls

[nuclei.py](nuclei.py) checks the SHA-256 of each required source, group assignments against GEO titles and GSM accessions, equality of all feature dictionaries, unique barcodes within libraries, nonzero integer counts, sparse matrix size and lossless recovery after local caching. Use unique mouse Ensembl gene IDs. Join genomic lengths from [recount3 mouse M023](https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/annotations/gene_sums/mouse.gene_sums.M023.gtf.gz) by versionless ID. Span is end minus start plus one. Exon length uses the gene-sum annotation field. All 32,285 features matched. Repeated gene symbols are not used for name-based comparisons.

For each library separately, retain genes detected in at least three nuclei for filtering, then require more than 200 and fewer than 3,000 observed features and less than 1% mitochondrial counts, following the R sketch. For expression after selection, keep all raw features to maintain a common dictionary and total. Alternative checks include retaining all genes at the filtering step and inclusive boundaries. Changing the inequalities does not explain the 13-week control discrepancy. See [quality](results/quality.csv) and [flow](results/flow.csv). The paper also removes clusters, so the final 51,663 in Figure 1C represent a later stage than the 54,456 reported immediately after filtering.

## Independent marker assignments

[cells.py](cells.py) defines five panels of ten markers. The largest number of distinct genes detected must be at least three and strictly exceed every other panel. Ambiguous cells are left unassigned. Marker sets exclude the 20 selected genes. These rules need no integration or treatment labels. Cell labels remain approximate, especially precursor and immune subsets. MBP and PLP1 are held out of the primary definition. The five panels, lineage, myelin, precursor-associated and other diagnostics are given in the code. The neuron panel contains some genes that can genuinely be expressed in other cells, so requiring zero is a stringent diagnostic, not a purity test.

The main oligodendrocyte gate uses Mog, Mobp, Mag, Opalin, Ermn, Cnp, Mal, Gjc2, Myrf and Aspa. Other gates require no neuron marker, five oligodendrocyte markers plus lineage evidence, or markers from another lineage and myelin panel. A relaxed filter allows fewer than 5,000 features. Myelin subgroups split at the pooled within-age median. This split replaced an empty high group at a pilot threshold of 4%. Some strict gates contain very few cells. Check the denominators in [gate diagnostics](results/gates.csv) before interpreting their outcomes.

To balance measured features, create strata within age by the floor of five times log₂ total counts and the floor of feature count divided by 150. For the broader balance check add the number of immature markers capped at two, presence of any of the ten neuronal markers and the floor of log₂(myelin percentage + 0.25). Weight every nucleus in a stratum by the smaller of the two arm sizes divided by its own arm size, dropping unmatched strata. This yields equal total weights and the same stratum weights in both arms. The procedure is coarse and leaves residual differences inside bins. It could also condition on disease consequences. Six-week total weight in each arm was 2,282, with 2,899 and 3,678 nuclei having positive weights. Matching is a sensitivity check.

## Expression, selection and bounds

[effects.py](effects.py) uses the gene-level arithmetic mean of counts per 10,000 molecules per nucleus in each gate and library. Column **cell** is the log₂ ratio AR-97Q to wild type. To keep zeros finite, add an equal rate of 0.5 counts per smaller total library to both arms, scaled to 10,000. Column **pool** sums raw counts before normalizing and uses the same offset. Column **plus1** instead adds one to both mean rates per 10,000 to compare with the workbook. It most closely recovers the reported values. This choice was evaluated against the workbook. Column **detect** gives the difference in fractions with at least one count. The table in the main report uses the cell measure. Expression-gated summaries retain at least 50 counts pooled over the two groups including weights. Genomic span controls exclude the selected 20, use unique protein-coding symbols and call genes over 500,000 bases long. Coverage therefore varies.

The four Figure 6A sheets have a first block of significant genes ordered by effect, a gap and a second block. Retain only rows with the original adjusted P below 0.05. Skip spreadsheet dates stored instead of names and ambiguous labels. Upper and lower tails retain original ranks before omissions. The four genes shared in the first 20 at weeks 3, 6 and 9 are Asic2, Fam155a, Meg3 and **Rbfox1**. Figure 6A agrees with the workbook on that gene. The text on page 8 says Rbfox3. Use the workbook’s ordered rows rather than assuming every label in the diagram is present. See [concordance](results/workbook.csv), [tails](results/length_tails.csv) and [selected genes](results/selected.csv).

[exclusions.py](exclusions.py) sorts per-nucleus rates in the fixed 13-week control oligodendrocyte group. Dropping the highest or lowest k values gives exact deterministic bounds for the retained mean. For the two combined outcomes form each nucleus’s sum first and impose a single deletion set per sum. These bounds use the unmodified mean rates, with no added counts. A separate subset may realize each individual bound. They do not account for different marker gates, technical processing, or changing the disease sample.

## Reproduce locally

Use Python 3.12 and [pinned packages](requirements.txt). Obtain all 24 GSM files and GSE248684 series matrix, the supporting workbook ending s032.xlsx and the M023 annotation from [sources.tsv](sources.tsv). Put them in one input directory under their recorded names. The two additional arguments denote a new private working directory and a new output directory. Keep those separate. In the study directory, use the commands below with assertions enabled.

```sh
python3 nuclei.py INPUT CACHE OUT
python3 cells.py INPUT CACHE OUT
python3 effects.py INPUT CACHE OUT
python3 exclusions.py INPUT CACHE OUT
```

The first pass reads matrices sequentially and stores only the sparse caches locally. The output directory contains summary CSVs. Nuclei, barcodes and source workbooks are excluded from the publication. Different software versions or rounding can affect the last digits.
