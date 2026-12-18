# Denervated muscle can show a large Uchl1 difference at similar Chrng induction

**P63k, P63l, P63m · AI-assisted, preliminary · 18 December 2026, 19:38–19:53 UTC**  
[Source, coordinates and normalization](README.md) · [Original GEO collection](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253469) · [Related SBMA mouse nuclei](../../aldehyde/uchl1/cell-results.md)

**Why an SBMA lab might care.** High muscle UCHL1 is compatible with several responses to damage. Even after the same nominal nerve lesion, *Uchl1* can differ far more than conventional denervation markers. Check sample handling, muscle location, denervation severity and RNA structure before interpreting an SBMA muscle change as a direct measure of nerve loss, a source of circulating protein or a reason to inhibit this enzyme.

![Intact and denervated sides in the same experiment](pairs.svg)

These are group means from left or right gastrocnemius, three libraries in each strain and side combination. The numbers in the plot give C57BL/6 minus BALB/c. Differences are between mean log₂(abundance + .5) values. The samples were collected two weeks after a right sciatic lesion. “Intact” is the **contralateral** left side under this protocol. It is neither a pre-injury value nor necessarily normal. The chart compares different sets of libraries and shows no individual trajectories.

## P63k · A difference before considering the injured side

A large difference in the *Atp2a2* response suggested comparing slow-muscle markers. The first check compared *Myh7, Tnnc1, Tnni1* with *Myh4, Tnnc2, Tnni2*. The mean slow-minus-fast contrast was **6.48 units higher in BALB/c** on the left but just 1.92 higher on the right. A smaller initial difference for the fast markers can make unequal sampling of oxidative regions easy to miss.

We predicted the same ordering and attenuation for genes selected from independent reference experiments. Withhold the displayed targets and additional controls. Of 9,905 genes averaging at least one unit in both studies, rank genes in each direction by the **smaller** oriented change in untrained type I soleus vs IIb EDL fibers and 3-month whole soleus vs EDL. Use 50 at each end. A third study comparing soleus with gastrocnemius in four age and exercise conditions showed slow-minus-fast differences of +5.36 to +5.88. These controls compare muscles as well as composition.

* In GSE253469, 45 slower and 50 faster markers were usable. The BALB/c excess was **+1.36 on the intact side** (all nine between-strain orders) and **+.27 on the denervated side** (seven of nine). The score is much less extreme than the initial six genes. With offsets .05 and 1, the left difference ranges +1.16 to +2.02 and the right difference +.23 to +.42.
* A selected stromal panel differed by +2.11 and +.69 in the same direction. Many other cell populations may vary. *Myh6* differed remarkably (+5.29, +6.48) but *Mybpc3*, *Nppb* and *Tnni3* were near the floor. This gives little basis to attribute the result to cardiac tissue. *Tnnt2* itself rose in both denervated groups.
* No anatomical compartment can be identified. Gene regulation after injury, genetic background, batch, muscle use, sampling depth and tissue admixture can all produce these differences. The [strain comparison by Totsuka and colleagues, PMID 12851421](https://pubmed.ncbi.nlm.nih.gov/12851421/) concerns soleus, not regional gastrocnemius. We inspected its abstract only.

**Impact 4/10.** High confidence in the conditional contrasts, low in the reason for them. Record location, depth and fiber mix in an SBMA comparison. A balanced study with documented regions could show whether this explains the two sides.

## P63l · Uchl1 is unusually different even among other stress markers

On the denervated side, the **C57BL/6 excess for Uchl1 was 4.42 log₂ units** or about 21-fold on this shifted scale. All nine library comparisons favor C57BL/6 by 3.49 to 5.53 units. Removing one library at a time leaves the mean difference at 3.95–4.80. The comparable left difference was +.26 with deletion estimates −.25 to +.67. The C57BL/6 right-minus-left difference was +6.84 vs +2.68 in BALB/c. All nine orders in each strain favor higher expression on the injured side.

This result was noticed during the P63i marker screen. We predicted alignment with *Ankrd1* and weaker effects in markers of the myotendinous junction (MTJ). *Ankrd1* was +1.60 on the denervated side, but the six-gene stress average only +.22. *Scn5a* was +2.38. The five-gene MTJ average was −.06, with independent Kim MTJ-A and MTJ-B panels +.04 and −.39 and Petrany +.05. The Kim repair panel gave +.09. These bulk averages do not estimate cell numbers. No single pattern covers all the genes.

Most importantly, *Chrng* rose +8.10 in C57BL/6 and +7.48 in BALB/c. *Myog* rose +5.57 and +4.73. *Sln* rose +12.23 and +10.48. All give strong directional evidence of a muscle response in both groups. They cannot establish equal nerve injury. *Uchl1* was greatest in the group with **less** slow-marker expression. [Gao et al., Fig 1 and Fig 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC6718320/) previously showed basal oxidative enrichment and induction after denervation even in fast EDL. Protein localization can change with injury. [Vasu et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC2770087/) had already reported co-elevation of *Sln* and *Uchl1* under antioxidant deficiency.

**Impact 5/10.** High confidence in a marked RNA difference in these tables. Low confidence in a genetic explanation or generalization to SBMA. Potential 7/10 if this uncoupling replicates in comparably denervated, composition-matched material with the corresponding protein and force change. Do not transport this to blood without measuring the relevant compartments.

## P63m · Is it an annotation artifact?

The unusually high rank was unforeseen. It prompted two follow-up checks.

1. *Uchl1* has the largest C57BL/6 minus BALB/c right-side difference among all 23,577 matched genes using .5. Its rank falls to 14 with .05 and 45 using mean exonic coverage with .01. Restrict to genes above one in **every** right-side library and remove offsets. It ranks first among 9,317 by table and 9,295 by track. For the right-minus-left difference of effects at offset .5 in these restricted sets, its ranks are 2 and 3. Ranks are descriptive. This filter uses the outcomes. Many genes can have large ratios near zero.
2. On the [verified coordinate system](README.md#p63j--which-genome-do-the-tracks-describe), mm9 chr5, NM_011670 exons 1 and 2 overlap NR_102714 (*Uchl1os*). The [antisense RNA](https://pubmed.ncbi.nlm.nih.gov/23064229/) can regulate translation in other settings. **Each of seven nonoverlapping exons 3–9 shows all nine orders in the same direction**, with mean log differences +4.28 to +5.29 using an offset of .01. Pooled exonic signal there gives +4.51. There is no signal on the four distinct antisense exons on either right-side group. The very short second sense exon gives zero, and exon 1 is weak. Excluding the overlapping sequence barely changes the result. This does not establish which transcript was present. The track includes both strands.

**Impact 5/10** for interpreting the large contrast. High confidence it is distributed across exons, low for a biological cause. The tracks share reads with the tables. Technical confounding and the unusual 5′ coverage remain open. These are three views of one experiment, with only three libraries per cell and unknown within-animal matching. There is no confirmatory significance claim.

## Rerun

Run [P63b,i,j](README.md#replay) first. Use the same environment plus scikit-learn, threadpoolctl and the [P59 panel inputs](../../aldehyde/uchl1/cell-methods.md). No need to download the nucleus count matrices. [Reference muscle sources, accessions and sample keys](../../ligand/tissue-methods.md) are GSE244547, GSE287451 and GSE198266. [Kim](https://pmc.ncbi.nlm.nih.gov/articles/PMC7732842/) Supplementary Data 3 and [Petrany](https://pmc.ncbi.nlm.nih.gov/articles/PMC7733460/) Supplementary Data 2 supply independent lists. Use every available nonreserved name here, without the nucleus detection threshold used elsewhere. Sets can overlap.

```sh
set -e
mkdir -p panel_inputs
python -B strains.py inputs cache panel_inputs results --fetch
python -B exons.py inputs results --fetch
python -B pairs.py results check.svg
```

[Training, markers and all 21 panel comparisons](strains.py) · [Exon and rank checks](exons.py) · [Chart](pairs.py). Marker and panel files use BALB/c minus C57BL/6 for the cross-strain contrasts. The chart reverses that sign. Exon and rank outputs use C57BL/6 minus BALB/c. The local overlap formula independently reproduces both transcript summaries in each of 12 tracks to within .00001. No raw tracks are redistributed.

**20:12 UTC update, P63n.** [Direct read checks](raw.md) support the right-side RNA difference. The sequencing identifiers are completely confounded with the strain labels in all 4.8 million sampled records. Do not interpret the plot as a strain effect.
