# Does Relb move toward wild type after treatment?

[SBMA Open Research](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　/　Muscle biology  ·  RNA interpretation

**The answer depends on how the RNA counts are scaled.** In [Kuo et al., Supplemental Table 4](https://doi.org/10.1172/jci.insight.203215), *Relb* is lower in vehicle-treated mutant mice than in wild type. It rises after antisense oligonucleotide (ASO) treatment. The two published log₂ changes nearly cancel (−0.698 and +0.686). It is reasonable to read those estimates as movement toward wild type under that model.

### What happens when we go back to the counts?

We checked the [52-week muscle data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) using four mice per group. Each value is a group mean divided by the wild-type mean under the same scaling. **1.00 is the wild-type reference.**

| Scaling on the same 12 libraries | Mutant on vehicle | Mutant on ASO | Interpretation for *Relb* |
|---|---:|---:|---|
| Median of ratios to a shared reference | 0.616 | 0.997 | Closer to wild type |
| Counts per million total reads | 0.984 | 1.336 | Farther from wild type |

Both summaries agree on an increase relative to vehicle. They disagree on whether the starting level was low and the treated level approached wild type. In contrast, *Nfkb2* stays above wild type under both calculations and rises further after treatment.

The two methods make different assumptions about what stays stable across samples. These descriptive checks do not give them equal statistical weight or overturn the published model. RNA alone cannot establish activity of a protein signaling pathway.

[Recheck code and file fingerprints](../../../molecular-evidence/recheck_counts.py) · [Published source model](../../../biomarker-cross-checks/METHODS.md) · [Wider muscle analysis](../../../molecular-evidence/README.md)

---

[Current guide](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　·　[Full library](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/library.md)　·　[New work](https://github.com/magruder-tools/sbma-open-research/branches/all?query=research%2Fsprint-)　·　[Methods and corrections](about.md)

Independent, AI-assisted review of published evidence. Preliminary findings for discussion. No medical advice.
