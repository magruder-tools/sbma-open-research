# Could line composition contribute to the Hwang contrast?

**Decision.** Ask about cell state and independent clones before interpreting this comparison as a selective effect of the AR repeat. There is a specific reason to include BCOR in that question. The RNA data do **not** establish a BCOR variant. Several unrelated genes are also very low in the same samples. The data are compatible with several biological or technical explanations.

[Recorded question and exclusions](bcor-plan.md) · [Underlying count checks](counts.md) · [Recomputed table](refit.md) · [Hwang et al.](https://doi.org/10.1093/nar/gkae310)

## Why look at BCOR?

The [workbook reconciliation](supplement.md) moves the BCOR coefficient from about −1.18 to −8.48 on the corrected versus parental log₂ scale. The deposited RNA counts for the two conditions average 5 versus 1,691. NCBI's processing gives 2 versus 879.5. This is a large discrepancy between cultures. The two pipelines give different uncertainty estimates and do not establish why it occurs.

[Rouhani et al.](https://doi.org/10.1038/s41588-022-01147-3) reported recurrent BCOR mutations in human iPSCs. They describe transcript differences in blood-derived lines from a panel of 78 donors and impaired neuronal differentiation in a separate small comparison. [Puigdevall et al.](https://doi.org/10.1016/j.xgen.2023.100280) found that damaging somatic variants could affect the yield of dopaminergic neurons. They also report that higher BCOR RNA in dopaminergic neurons was associated with *lower* final neuron abundance. RNA level is an unreliable substitute for genotype or protein function. The relevant cell type, differentiation stage and study design differ here.

## An external comparison with mixed results

If the low-BCOR line has a similar state to the BCOR-associated iPSC group in Rouhani et al., genes relatively high in that reference should be higher in the corrected than in the parental cells, and the converse for genes relatively low. We tested this [before assessing the reference gene list](bcor-plan.md), but after observing low BCOR and high FOXC1. Both were excluded. This analysis is exploratory.

For each set, the score is the logarithmic change for higher genes minus the logarithmic change for lower genes, with equal weights on each side. A ratio of 1.07 means the two geometric mean changes differ by a factor of 1.07. It does not measure the fraction of cells in a particular state. Results use the two corrected samples relative to the two parental samples.

| Fixed rule | SBMA, study | SBMA, NCBI | SCA1, study | SCA1, NCBI |
|---|---:|---:|---:|---:|
| All eligible genes | 1.035 | 1.031 | 1.001 | 1.003 |
| Strongest 25 per side in the reference | 1.217 | 1.237 | 0.870 | 0.910 |
| Strongest 100 per side | 1.072 | 1.115 | 1.007 | 1.002 |
| Strongest 100 per side eligible in both diseases | 1.039 | 1.059 | 1.006 | 0.996 |
| Strongest 100 per side, also excluding inspected examples | 1.090 | 1.109 | 1.004 | 0.993 |

- Of 7,372 eligible SBMA genes, 3,918 move in the predicted direction and 3,454 in the opposite direction. Spearman correlation between reference statistics and changes in these cultures is only 0.055. The main 200-gene comparison is also mixed, **106 of 200** moving as predicted. The signed difference is positive for all four sample comparisons and after any single gene or sample is omitted. One of six allocations of those four samples gives this high a score. These are paired comparisons of reused samples.
- Requiring eligibility in *both* diseases reduces the study ratio to 1.039, with three of four pairs positive. Agreement depends on which genes are measurable. The SCA1 comparator does not show the same overall shift. This comparison uses another background and another disease, so it cannot by itself establish specificity.
- Applying the rule to the earlier human series, controls versus SBMA, gives 1.112 and 1.004 across the two arms of Ogura and Onodera respectively. Two of ten and sixteen of 35 donor allocations do at least as well. Neither study establishes that a BCOR change caused its observed expression differences. Eligibility is based on the earlier common gene set and the exact 200 genes can change. [Other studies](results/bcor_other.csv)

## The individual examples are more informative than the average

Rouhani et al. highlighted PAX7, TBX1 and PAX3 during neural induction. **All three rise in every corrected versus parental SBMA pairing** under both quantifications. In the study measurements the ratios are 3.57, 1.74 and 2.42. In the NCBI counts they are 3.60, 1.68 and 1.91. PAX3 abundance is modest. A separate early marker, FOXC1, is 4.32× in the study data. It was part of the motivation for the test. These genes can also reflect ordinary differences in lineage composition and positional identity.

The corresponding late neuronal pattern is incomplete. DCX decreases modestly, TUBB3 is close to one and FOXG1 changes in the opposite direction from a parental mean of zero. PITX2 is opposite the early expectation. Several other early markers have very low counts. This is partial resemblance across cell types. A simple claim of globally failed neuronal differentiation or a specific BCOR defect exceeds the evidence.

**Most informative existing records to check.** Whether the RNA libraries correspond to the same clones and stage as available quality checks, whether the unusually low transcripts recur in independently derived cultures, and whether existing genomic or protein measurements address BCOR status in the actual differentiated samples. The chromosome-wide RNA check offers little evidence of broad loss. Without new independent information we cannot separate this pattern from the AR contrast in these four samples.

## Audit trail

[Scores and sensitivity](results/bcor_scores.csv) · [Marker data](results/bcor_examples.csv) · [200-gene sets](results/bcor_100.csv) · [Mapping](results/bcor_mapping.csv) · [Code](bcor.py)

The public reference is Supplementary Table 13 in the [Rouhani workbook](sources.tsv). This worksheet contains only 10,486 entries meeting its reported significance criterion. Other worksheets are not used. Direction is checked against all seven early examples in the source paper. Match exact stable IDs and unambiguous symbols, discard competing assignments and require median count of at least 10 over each four-sample set by default. Rank each side by the magnitude of its reported Wald statistic. Vary the threshold and omissions as specified in the [plan](bcor-plan.md). Use the same sample-level scaling as in [the primary comparison](related.md). A zero in the per-side column denotes the whole eligible set.

```sh
python3 bcor.py INPUT NEW NCBI CACHE REPLAY
```

Folder meanings are given in [the count check](counts.md). [Developmental context](development-plan.md) and [the projection of the SBMA list itself](refit-plan.md) address different questions. Neither can supply independent genetic information about these lines.
