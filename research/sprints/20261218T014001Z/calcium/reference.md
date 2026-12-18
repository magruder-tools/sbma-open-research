# In human muscle, SLN tracks the fast fibers. Its ratio to ATP2A1 can do the opposite.

**P61t–u · 18 Dec 2026 18:37–18:46 UTC · AI-assisted, preliminary**  
[The SBMA observation](README.md) · [Fiber mixture test](mixture.md) · [Source checks and calculations](fibers_human.py) · [Independent R check](typed.R)

**A practical control for the next SBMA biopsy study.** In 15 trained men, the RNA for both sarcolipin (SLN) and the fast calcium pump (ATP2A1) was higher in the fast pool of fibers from each man's biopsy. The pump difference was larger in all 15. That matters because losing fast fibers can raise a ratio of these RNAs even as **both** fall. A credible claim that a pump regulator is selectively elevated requires the two separate abundances, the basis of normalization, and fiber typing. Include the slow pump and phospholamban too.

**Follow-up 18 Dec 19:15 UTC.** [P62a–f](single/) replicate the fast versus slow RNA directions, then find an important exception within fast fibers. SLN peaks in IIa-like fibers, while ATP2A1 continues to rise toward IIx. Their ratio can reverse direction depending on which fast fibers change. The inhibitor gradient did not carry over to whole tissue at a given fast percentage in P61u.

## P61t · A within-biopsy test

**What was already known.** [Rubenstein et al., Table 1 and Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6959232/) report SLN and ATP2A1 as human fast markers (+1.56 and +2.65 in log₂ units), and ATP2A2 as a slow marker. That comparison is nine older men. It is independent of the [small young male protein study, Fig. 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC3865254/) to the best of our knowledge. We found the RNA table after proposing the check but before examining counts. We predicted higher SLN and ATP2A1 and a lower SLN/ATP2A1 ratio in additional trained men's fast pools. The unit is a **person**. The two RNA pools at each time are from a common vastus lateralis biopsy, sorted by myosin heavy chain using SDS-PAGE.

[Raue et al., study record](https://pubmed.ncbi.nlm.nih.gov/38095016/) · [GSE236600](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE236600) is the union of [GSE130977](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130977) and [GSE235781](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE235781). We verified that all 18 and 81 sample keys together exhaust this release. The design describes 100 samples. A young exerciser's slow baseline pool is absent from these files. The older untrained men's baseline pairs in the first release are **the same comparison** as in Rubenstein. The other 15 complete baseline pairs are 8 lifelong exercisers and 7 young exercisers. The 25 postexercise pairs include repeated measurements. No evidence here of training effects or an independent postexercise cohort.

**Type IIa minus type I, before exercise, additional trained participants.** Paired mean difference of log₂(CPM + .5), two-sided 95% paired t interval, then number of higher measurements in the fast pool. Intervals are descriptive, unadjusted and assume independent participants.

| Marker | Difference | Interval | Higher in IIa |
|---|---:|---:|---:|
| SLN | +1.45 | +1.10 to +1.79 | 15/15 |
| ATP2A1 | +4.28 | +3.65 to +4.91 | 15/15 |
| ATP2A2 | −5.77 | −6.46 to −5.09 | 0/15 |
| PLN | −1.65 | −1.96 to −1.34 | 0/15 |
| CANX | −.33 | −.79 to +.12 | 5/15 |
| SLN relative to ATP2A1 | −2.83 | −3.60 to −2.05 | 0/15 |
| SLN relative to both pumps summed | +.78 | +.21 to +1.34 | 11/15 |

MYH2 and TNNC2 increased and MYH7 and TNNC1 decreased in all 15 comparisons. Using median-ratio normalization instead of CPM changed the SLN sign for one man. Mean SLN remained positive at +1.61. The two main ATP2A1 results retained the sign in every pair. All three directions held at baseline with no offset, .05, .5 and 1 CPM. Among all 24 baseline pairs, 23 had higher SLN and all 24 higher ATP2A1, with 22 lower SLN/ATP2A1. Median SLN CPM was 2,792 in slow and 8,516 in fast pools. At four hours after exercise all 16 trained pairs supported all three predictions.

**Caution about normalization.** The 9 older untrained pairs gave +1.23 for SLN and +2.81 for ATP2A1 on our scale. This is a direction check. Rubenstein used DESeq2 with regularized log expression for profiling. Our contrasts use mean paired log CPM. Over all baseline pairs, CANX RNA was lower in fast pools (−.47), so ATP2A1/CANX was even more fast-enriched (+4.20). This cannot validate the calnexin **protein** loading standard in SBMA. Fajardo's similar protein fold changes led to a [conditional numerical limit](mixture.md) for the protein ratio. These RNA measurements give good reason to attach little biological weight to that particular number. Protein turnover, antibody specificity and transcript lengths matter. Pump sums of uncorrected read counts are especially sensitive to the latter.

## P61u · A different tissue collection

We expected a much weaker association in bulk. [GSE200398](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200398) contains 24 vastus lateralis samples with percentage fast and age fields. Three related papers cite or are linked to the same release. [Semenova §2.3.1 and §2.5](https://pmc.ncbi.nlm.nih.gov/articles/PMC9737696/) describe staining for slow and fast myosin in serial sections, including hybrid fibers, and 18 sequenced athlete samples. [Kozuma, transcriptomics methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12385711/) reports 23. [Sadaki, human participants and evaluation of muscle fiber composition](https://pmc.ncbi.nlm.nih.gov/articles/PMC12296675/) describe 24 men in the Russian gene-expression study and exclusion of three MYH4 outliers in one analysis. Their fast percentage of 50.3 ± 21.3 is consistent with the deposited 50.25 ± 21.27. Mean age is close (32.7 vs 32.96). Their Finnish series instead estimates fiber type **from RNA**, including the two pumps. We used only the GEO series. The sources strongly favor a histological percentage here, although the raw counts of stained fibers are unavailable. The reported slow and fast means need not sum to 100 if hybrid fibers count toward both.

**Spearman correlation with deposited percent fast.** Comparison of all samples, adjustment by linear residuals of ranks against ranked age, then bounds over all 134,596 possible 18-sample subsets. The bounds check sensitivity to inclusion. They are neither confidence intervals nor an attempt to infer which samples appeared in a paper.

| Marker | All 24 | Adjusted | Any 18 |
|---|---:|---:|---:|
| SLN | +.865 | +.862 | +.713 to +.965 |
| ATP2A1 | +.75 | +.74 | +.58 to +.89 |
| ATP2A2 | −.79 | −.78 | −.95 to −.62 |
| SLN relative to ATP2A1 | −.29 | −.27 | −.75 to +.18 |

SLN was as closely associated with the fast percentage as several conventional markers in this small series (MYH2 +.88, MYH7 −.89). SLN relative to ATP2A2 reached +.94 after exploring multiple ratios. The ratio to ATP2A1 can be much less informative than either component. Exercise, training selection, fiber area and other cell types limit interpretation. An RNA marker that handles variation across healthy people can still fail during muscle remodeling.

**Ratings.** P61t and P61u each 5/10. High confidence in these RNA directions for the deposited samples. Moderate for generalizing to other healthy men. Low for diseased tissue and for numerical transfer to proteins. These are reference checks with **no SBMA group**. Together with [P61k and P61r](mixture.md) they favor direct paired measurement in matched patients and disease controls. A shift from human IIa to I alone is an awkward explanation of SLN up with SERCA1 down under constant profiles. That argument remains conditional on the assays and sample overlap.

## Reproduce

Use Python 3.12, pandas 2.2, NumPy, SciPy 1.17 and R 4.5 with data.table and gzip. Run from this directory within the full sprint tree.

```sh
mkdir -p cache
python -B fibers_human.py inputs cache checks --fetch
Rscript typed.R inputs checks
```

The script verifies metadata, cohort, timing, counts, file keys and hashes. [The hum lookup](../muscle/data.csv) supplies gene names only. See [challenge.py](../ligand/challenge.py) for median ratios based on genes positive throughout. Exclude ERCCs and other rows outside ENSG identifiers from library totals. Report paired effects, ordinary two-sided sign tests, abundance checks, bulk ranks and subset extrema. All 23 individual genes, 10 derived measures, five overlapping group definitions, two times and multiple scalings are exploratory. Do not treat the many sign tests as preassigned independent comparisons. A second parser in R checks 60 paired means and sign counts against the file headers and 6 bulk ranks against the deposited percentage field. Both passed. No individual profiles are reproduced.
