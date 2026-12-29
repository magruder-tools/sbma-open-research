# A heart signal at exon 1b and a gap in the muscle evidence

**29 December 2026 · [Prediction](start-plan.md) · [Track summaries](results/caps.csv) · [Peak calls](results/peaks.csv) · [Version problem](README.md)**

A junction leaving the alternate exon cannot reveal where a transcript began. We looked for an independent measurement closer to that question, using the [FANTOM5 promoter atlas](https://doi.org/10.1038/nature13182). Cap analysis of gene expression (CAGE) maps capped RNA ends. It cannot by itself establish which exons follow, whether a cap reflects primary initiation, or which protein was translated.

**The heart prediction held for raw tags. There was no robust peak call at 1b.** In the human hg38 reprocessed7 tracks served by [UCSC](https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position=chrX%3A67541001-67572000&fantom5=full), the nearest robust forward peak in the retrieved interval ends 17,862 bases from the older .2 transcript start. The canonical start at 67,544,021 falls in a robust peak. The individual read-count tracks give additional information.

| Public track or group | Tracks | Tags inside .2 first exon | With 50-base margin | Canonical region |
|---|---:|---:|---:|---:|
| Adult left ventricle | 1 | 12 | 13 | 14 |
| Pooled adult heart | 1 | 15 | 17 | 45 |
| Pooled adult skeletal muscle | 1 | 0 | 0 | 119 |
| Soleus muscle | 1 | 0 | 0 | 5 |
| Adult spinal cord | 3 | 0 | 0 | 43 |
| Other adult hearts, disease labels | 2 | 25 | 30 | 56 |
| Primary skeletal muscle cell preparations | 15 | 0 | 0 | 446 |
| Control myoblast differentiation series | 25 | 0 | 1 | 541 |

The first two heart tracks also have 2 and 4 forward tags within ten bases of the historical start. The pooled count track across the atlas has 123 forward tags and 26 reverse tags in the .2 first exon. Local forward tags are detectable in heart even though the atlas does not label a robust peak here. Adult skeletal muscle, soleus and spinal cord show low or undetected activity in this particular window. Summing the columns does not give an isoform fraction. The windows differ in width, and RNA stability, recapping, technical depth and cohort composition can affect the readout.

**Where this changes the research question.** The [2021 SBMA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8378820/) describes abundant AR-2 transcript in human myoblasts. Their myoblast RNA-seq pipeline used GENCODE v29. Its [historical AR annotation](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV29;chrom=chrX;start=67544020;end=67730619) indeed includes .2 beginning at 67,568,889. A later model can share that whole segment while beginning elsewhere. FANTOM samples differ from the study’s cultures. We have not established which molecular forms contributed to each assay, or whether a different local start accounts for the findings.

The evidence favors **heart as a positive tissue comparison for a local start**. In muscle it makes more sense to ask which capped 5′ ends connect to 1b and the common downstream region in matched material. Independent evidence for endogenous AR45 protein would remain valuable even if starts differ across contexts. The findings discourage equating all signals containing 1b with one specific transcript model. They do not refute the therapeutic observations with introduced AR45.

## Reading the data

Counts are raw forward-strand tag totals in one-based inclusive genomic intervals. Exon 1b for .2 spans chrX:67,568,889–67,569,022. Its margin spans 67,568,839–67,569,072. For context, the canonical region spans 67,543,800–67,544,200, chosen after seeing the locus. We weighted intervals by overlap length and counted no signal in gaps. Pooled tracks combine people. The 25 control time points represent repeated differentiation observations across three donor labels. They are not 25 independent donors. The primary cell panel covers myoblast, satellite, skeletal muscle and differentiated cell labels. Two diseased hearts, primary cell studies, the time course, fetal skeletal muscle and adult prostate were additional comparisons after viewing the first tissue results. All queried samples are retained in the table, including the last two omitted from the display.

[Reader](caps.py) · [UCSC queries and hashes](caps.tsv). Hashes cover the named data columns, excluding request timestamps and embedded HTML. The raw database files stay in the local cache. Retain the work of the FANTOM Consortium and the UCSC Genome Browser as the primary source for these observations.
