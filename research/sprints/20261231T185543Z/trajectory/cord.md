# A neonatal peptide change does not establish a shared developmental response

[Prior question](cord-plan.md) · [Source of the mouse lists](pool.md) · [Hirunagi et al.](https://doi.org/10.1038/s41467-026-70244-2) · [New question about Mid1](mid-rest-plan.md)

**The prediction was only weakly supported.** In day-seven whole spinal cord from AR-97Q mice, Uts2b is lower in the AR-ASO arm than in untreated animals. That difference remains after comparison to several neuronal backgrounds. Its developmental companions give an unstable result. The data do not establish a change in the number or state of a specific motor pool.

## A deliberately harder test

The embryonic source lists have nine genes in common. We removed Uts2b and Isl2 before scoring them. Uts2, a different precursor, was already absent. The remaining seven are 2310030G06Rik, Layn, Ntf3, Kcnj12, Slc35f2, Scg5 and Plet1. Five of seven fall, but removing just one of the six animals can reverse the average direction. After removing the largest absolute gene effect the ratio is 0.988. Even without an offset, the ratio of sums of the two groups' mean TPM values is 0.974.

| Day-seven result, AR-ASO / untreated | Ratio | After dropping any one animal | Relative to neuronal reference |
|---|---:|---:|---:|
| Uts2b | 0.644 | 0.588–0.722 | 0.726 |
| Fam135b | 0.851 | 0.803–0.890 | 0.960 |
| Seven other genes | 0.958 | 0.892–1.031 | 1.080 |
| Lumbar list, 92 genes after exclusions | 0.942 | 0.923–0.967 | 1.061 |
| Brachial list, 51 genes after exclusions | 1.042 | 1.013–1.081 | 1.175 |
| Six long genes | 0.867 | 0.843–0.881 | 0.977 |
| Three cholinergic genes | 0.798 | 0.736–0.846 | 0.898 |
| Neuronal reference, 221 genes | 0.887 | 0.859–0.918 | — |
| Myelin reference, 77 genes | 1.227 | 1.135–1.279 | — |

The comparison uses each gene's mean log₂(TPM + 0.5) within an arm. Ratios are back-transformed log differences. Panels weight members equally and remove any overlaps from the denominator. Alternative denominators matter. Uts2b relative to the six motor markers is 0.753 and the corresponding seven-gene result is **1.120**. Uts2b relative to a ten-gene neuronal panel is 0.707. These shifts can reflect relative RNA abundance, individual cell types, sampling or maturation. This treatment contrast does not isolate receptor regulation or benefit. We made no per-gene claims of statistical significance.

A broad compositional shift is plausible. Among 15,965 genes at median TPM ≥ 1, the median change is 0.937 and only 4,191 increase. This is close to the average of the reduced lumbar list. [Distribution](results/cord_background.csv) · [Gene measures](results/cord_genes_261519.csv) · [All panels](results/cord_panels.csv) · [Alternative references](results/cord_denominator_261519.csv)

## Check against other arms

| Contrast | Uts2b | Uts2 | Fam135b | Other seven | Six long genes | Neuronal reference | Myelin reference |
|---|---:|---:|---:|---:|---:|---:|---:|
| P7, 97Q / WT, GSE261519 | 0.985 | 1.058 | 1.195 | 1.031 | 1.108 | 1.156 | 0.782 |
| P7, 97Q / WT, GSE286003 | 1.023 | 1.235 | 1.036 | 1.042 | 1.111 | 1.144 | 0.749 |
| P7, testosterone / untreated 97Q | 1.073 | 0.930 | 0.825 | 0.954 | 0.953 | 0.929 | 0.952 |
| 13 weeks, 97Q / WT | 1.888 | 6.535 | 1.027 | 1.154 | 1.062 | 0.942 | 0.765 |
| 13 weeks, AR-ASO / untreated 97Q † | 1.043 | 0.733 | 1.043 | 1.018 | 0.958 | 1.032 | 1.273 |
| P7, 97Q / 24Q † | 1.530 | 1.176 | 1.319 | 1.169 | 1.106 | 1.129 | 0.848 |

† Separate input files and different submission dates for the two groups. Date is a flag for checking the design. No date effect has been established.

Three distinctions matter here.

1. Uts2b in the two neonatal 97Q versus wild-type comparisons is near 1. The lower value after AR-ASO occurs **below** wild type (0.634). Interpreting every decrease as restoration could be misleading. The [earlier source-data question](../../20261229T205741Z/neurons/p7.md) concerns different genes in a figure. These estimates use the deposited TPM values.
2. At 13 weeks, Uts2 is particularly high. Comparing arithmetic means gives 6.82, as in the [previous study](../../20261229T205741Z/neurons/mouse.md). The other seven markers are also higher, six of seven by sign. The three cholinergic genes average 1.294. These shifts are much smaller than the Uts2 difference. No lineage or anatomic level can be assigned from this tissue.
3. All six long genes increase at 13 weeks in 97Q versus WT. Their 1.062 ratio becomes 1.128 against the 221 neuronal references, 1.116 against 38 longer neuronal references and 0.915 against six motor markers. This whole-tissue result and the [single-nucleus results](../glia/README.md) can coexist. The assays measure different mixtures and RNA compartments.

[Second series](results/cord_genes_286003.csv) · [Second-series denominators](results/cord_denominator_286003.csv) · [Offsets for key genes](results/cord_key.csv) · [Offsets for panels](results/cord_sensitivity.csv)

## Provenance and reproduction

Seven archived tables cover 42 samples, three per group across [GSE261519](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261519) and [GSE286003](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE286003). The group labels follow the metadata, treatment fields, replicate numbers, column labels and mouse genotypes. No cross-study pooling. Submission dates differ for three 13-week AR-ASO samples and three AR-24Q samples relative to their respective comparators. The data are mm10 StringTie TPM. The mouse Ar row cannot distinguish endogenous and human transgene contribution. The mouse Rest row cannot resolve individual splice forms.

All 140 distinct mouse list symbols matched exactly. The core lists exclude Uts2, Uts2b and Isl2 when present. The further reduced lists also exclude prespecified targets and motor or neuronal markers, including Fam135b and Prph. Four duplicate-symbol rows in the Rest-ASO3 file were excluded. We kept original names, including Fam155a, and did not impute unavailable Hprt1 or Hist1h4h. Positive and negative changes by gene, arithmetic ratios of panel sums, leave-one-gene-out ranges, omissions of one animal or one per arm, and all 20 possible label allocations are in the tables. The allocations describe the sensitivity of a fixed comparison. The many exploratory comparisons are not independent.

[Sample ledger](results/cord_ledger.csv) · [Coverage](results/cord_coverage.csv) · [Exclusions](results/cord_exclusions.csv) · [Reference membership](../glia/results/cord_reference_genes.csv) · [Code](cord.py)

```sh
python3 cord.py /path/to/glia /path/to/devine results
```

Use the indicated files in the [glia](../glia/sources.tsv) and [trajectory](sources.tsv) manifests plus the saved reference table. General requirements appear in [methods](methods.md).
