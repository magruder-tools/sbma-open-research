# Which quadriceps controls belong to Figure 7?

[SBMA Open Research](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　/　Data reuse  ·  GSE193539

Before prioritizing genes from [Prakasam et al., Figure 7](https://doi.org/10.1038/s41467-023-36186-9), it would help to confirm the reference samples. [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) identifies GSM5813936–GSM5813939 as wild-type quadriceps. The group assignment in GEO order reproduces the reported directions across thousands of genes in the deposited comparisons.

**A check independent of the expression normalization.** We counted reads matching a fixed set of 11 skeletal-muscle genes in the first 100,000 first mates from each archived library.

| GEO group | Libraries | Matches per library |
|---|---:|---:|
| Wild type | 4 | 14–16 |
| AR100Q control | 3 | 6,364–12,295 |
| Treated AR100Q | 5 | 1,488–2,340 |

The difference is large enough that changing the reference group changes which genes appear to recover. The read screen cannot establish tissue identity, origin or the cause. The paper’s protein and functional experiments require separate evaluation.

**What would help?** Confirmation of the four wild-type accessions used for Figure 7, or a pointer to the analysis version and corresponding sample map.

[Published study comparison](../../20261218T014001Z/muscle/M05.md) · [Library-level counts](../../20261218T014001Z/muscle/results/read_prefixes.csv) · [Alternative reference tests](../../20261218T014001Z/comparator/README.md)

---

[Current guide](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　·　[Full library](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/library.md)　·　[New work](https://github.com/magruder-tools/sbma-open-research/branches/all?query=research%2Fsprint-)　·　[Methods and corrections](about.md)

Independent, AI-assisted review of published evidence. Preliminary findings for discussion. No medical advice.
