# Can the SBMA rows be ranked by effect size?

[SBMA Open Research](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　/　Data reuse  ·  GSE248085

**Check the alignment of the gene names and the numbers first.** In [Hwang et al., Supplementary Table 1](https://doi.org/10.1093/nar/gkae310), the same 336 genes appear in the negative block whichever way we read it. The ten genes with the largest absolute effects in the displayed SBMA list change completely when we identify rows from the counts.

### One example to verify

In the [PMC copy of the workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC11162781.1/gkae310_supplemental_files.zip), use the four normalized values in columns H–K. Undo the column scaling and compare those four numbers with the [GEO count files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE248nnn/GSE248085/suppl/GSE248085_RAW.tar). Row 1 is the header.

| Row | Printed name | Recovered counts in workbook order | Unique matching gene |
|---|---|---|---|
| 390 | CALCB | 156, 174, 341, 298 | BMPER |
| 534 | MAFA | 19, 19, 122, 76 | CALCB |

All 236 positive SBMA names agree, as do all 107 names in the SCA1 comparison. None of the 336 negative SBMA names agrees with its numeric row. A [new DESeq2 fit](../trajectory/refit.md) reproduces the reported coefficients and test statistics after matching. This is specific to the files checked. We do not know when the difference arose or which file the authors analyzed.

**The decisive check** is to compare the negative block against the original export with the gene IDs still attached.

### Run the check locally

Save the two archives above and [this short script](../trajectory/verify_table.py) in one folder. The script reads only those two local files. It uses standard Python 3.9 or later and checks the file fingerprints before calculating the matches.

```sh
python3 verify_table.py gkae310_supplemental_files.zip GSE248085_RAW.tar
```

[Full analysis and controls](../trajectory/supplement.md) · [Row crosswalk](../trajectory/results/supplement_rows.csv) · [Recomputed SBMA results](../trajectory/results/new_fit_sbma.csv) · [GEO study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248085)

The files here are independent checks awaiting review. The original publication remains the source of record.

---

[Current guide](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　·　[Full library](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/library.md)　·　[New work](https://github.com/magruder-tools/sbma-open-research/branches/all?query=research%2Fsprint-)　·　[Methods and corrections](about.md)

Independent, AI-assisted review of published evidence. Preliminary findings for discussion. No medical advice.
