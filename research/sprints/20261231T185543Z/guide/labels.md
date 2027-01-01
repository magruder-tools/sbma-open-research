# Which sample field gives the analysis groups?

[SBMA Open Research](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　/　Data reuse  ·  Motor-neuron development

**A single choice reverses the comparison in 24 human libraries.** For researchers reusing the [Devine et al. preprint data](https://doi.org/10.1101/2025.09.17.674754), a sample key would protect both the direction of a disease comparison and the interpretation of developmental timing.

| Public record | What changes |
|---|---|
| [E-MTAB-15765](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15765) | On each of days 7, 14 and 21, the description and genotype field assign all eight human libraries to opposite groups. Both give four per group. Group sizes alone cannot detect the problem. |
| [E-MTAB-15768](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-15768) | The mouse genotype field gives one genotype per age. The filenames indicate four samples from each of three genotypes per age. |

The audit reconciled 84 runs with 168 files. A second archive can carry the same submitted fields. Balance and agreement between deposits cannot tell us which key was used for estimation.

**What would settle it?** A public run-to-analysis-group key, or a pointer to the authoritative field and any exceptions. No personal identifiers are needed. Until then, retain the published direction as a file label and avoid assigning a raw-data disease effect.

[Stage-by-stage audit](../trajectory/labels.md) · [Count table](../trajectory/results/group_crosswalk.csv) · [Separate question about age-specific tests](../trajectory/README.md)

---

[Current guide](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/README.md)　·　[Full library](https://github.com/magruder-tools/sbma-open-research/blob/research/sprint-20261231T185543Z/research/sprints/20261231T185543Z/guide/library.md)　·　[New work](https://github.com/magruder-tools/sbma-open-research/branches/all?query=research%2Fsprint-)　·　[Methods and corrections](about.md)

Independent, AI-assisted review of published evidence. Preliminary findings for discussion. No medical advice.
