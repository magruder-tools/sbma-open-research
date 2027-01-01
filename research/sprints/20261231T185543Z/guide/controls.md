# Can the two mouse series be counted independently?

[SBMA Open Research](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　/　Study design  ·  Mouse spinal cord

**A reviewer combining the series needs to know which samples, if any, share animals or tissue.** In the day-seven data from [Hirunagi et al.](https://doi.org/10.1038/s41467-026-70244-2), the same-numbered libraries in [GSE261519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261519) and [GSE286003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286003) are each other’s closest expression matches for all nine possible pairs in the three control groups.

The comparison uses deviations from the group mean, so it asks about individual variation within wild-type, untreated 97Q and scramble controls. A common numbering scheme, litter, handling or tissue source could all contribute. We cannot establish animal identity.

**Why it matters for our analysis.** Excluding the matched contributions lowers our measure of agreement between the two REST-related contrasts by 63%. Five of six split comparisons still agree in direction. The 63% concerns a cross-study statistic. It gives no estimate of a change in treatment efficacy.

A group-level statement about shared animals or tissue would be enough to choose between independent and paired analyses.

[Figure and interpretation](../trajectory/pairing.md) · [Pairing calculations](../trajectory/pairing-methods.md) · [All comparisons](../trajectory/results/mouse_pair_arm_pairs.csv)

---

[Current guide](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　·　[Full library](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/library.md)　·　[New work](https://github.com/magruder-tools/sbma-open-research/branches/all?query=research%2Fsprint-)　·　[Methods and corrections](about.md)

Independent, AI-assisted review of published evidence. Preliminary findings for discussion. No medical advice.
