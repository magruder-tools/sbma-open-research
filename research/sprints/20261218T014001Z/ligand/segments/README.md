# Which Eda splice combinations can mouse muscle actually support?

**P60a · 18 December 2026 · forecast at 17:07 UTC, extended at 19:57, checked by 20:16 · AI-assisted and preliminary**  
[Response to applied ligand](../) · [Uchl1 in the same libraries](position.md) · [Reproduction](#replay)

**A short splice junction is insufficient to identify the EDA-A2 protein.** A2 is the ligand usually invoked for EDA2R. The two-residue choice that separates A1 and A2 is real. Other transcripts share that choice. A useful investigation should distinguish two adjacent splice decisions on the same RNA, then ask whether the protein and receptor-dependent response are detectable.

## A reference discrepancy with a practical fix

[Yan et al., PMID 11039935](https://pubmed.ncbi.nlm.nih.gov/11039935/) and [Hymowitz et al., PMID 14656435](https://pubmed.ncbi.nlm.nih.gov/14656435/) distinguish A1 and A2 by binding and structure. [Hashimoto et al., PMID 16423472](https://pubmed.ncbi.nlm.nih.gov/16423472/) describe nine mouse isoforms and additional receptor activities. We checked these abstracts. These studies do not identify the circulating or local product in human SBMA. Earlier project work already noted a missing exact mouse A2 protein match in Ensembl. Here the question is which *local* evidence would distinguish A2.

We checked [mouse UniProt O54693](https://www.uniprot.org/uniprotkb/O54693/entry), its isoform sequences, [RefSeq](https://www.ncbi.nlm.nih.gov/nuccore/NM_001177937.1), [UCSC mm10 refGene](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/) and [Ensembl GRCm39](https://rest.ensembl.org/lookup/symbol/mus_musculus/Eda?expand=1;content-type=application/json). All nine mouse RefSeq RNA lengths agree with the indicated mm10 models. Translating each annotated coding region gives exact A1, A2 and A3 matches for the following three accessions.

| Product | Mouse RNA | Protein length | Exon start | Exon end | Next exon starts |
|---|---|---:|---:|---:|---:|
| A1 | NM_010099.2 | 391 | 100395019 | 100395149 | 100396905 |
| A2 | NM_001177937.1 | 389 | 100395019 | 100395143 | 100396905 |
| A3 | NM_001177939.1 | 386 | 100395028 | 100395143 | 100396905 |

Coordinates are chrX, mm10, plus strand, one-based and inclusive. Protein lengths exclude the stop. Use mouse sequence features VSP_006471 and VSP_006469 for the two differences. Avoid transporting residue numbers between species. NM_001177941.1 also has the same short direct exit as A2 and A3. Two more models use the short donor and an **internal** next exon. Only NM_001177937.1 combines the earlier acceptor with that short **direct** exit among these nine records.

The inspected GRCm39 Ensembl models include the relevant sites but none shows all three corresponding coordinates **99438625, 99438749, 99440511** together. An RNA quantifier forced to choose among those models therefore cannot directly report this particular combination. Absence from its output cannot establish absence from tissue.

## Two denervation series have both shortened and extended junctions

We predicted detectable local support and poor precision. We examined [SRP196460](https://doi.org/10.1038/s41597-019-0185-4) and [SRP219834, GSE136627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627), previously used for gene-level [controls](../../muscle/M09bc-methods.md). Both sampled mouse gastrocnemius. There are four paired limbs per time point in the first series and seven denervated versus eight control libraries for the wild-type vehicle arm in the second, with individual matches unclear. Contralateral control limbs can compensate. Neither series is SBMA.

| Pooled across arms | Earlier of two incoming choices | Short direct | Long direct | Internal | Shorter direct | Both earlier and short direct in same library |
|---|---:|---:|---:|---:|---:|---:|
| SRP196460 | 74/86 | 31 | 17 | 12 | 2 | 11/56 |
| SRP219834 | 52/63 | 29 | 25 | 3 | 0 | 14/34 |

See the one-based data rows 766851–766856 and 416295–416299 of the respective recount3 junction region tables. These are alignment counts. A library with both features can still have them on different molecules. We include four specified exits. The first study also contains a single alternative incoming read to a different region and other internal-to-terminal junctions. The exercise is limited to RNA traversing the specified sites.

### What can two fractions tell us?

Even in an idealized experiment where the observed incoming and outgoing proportions *a* and *b* equal molecule shares in one population, only max(0, a+b−1) to min(a,b) is forced for their overlap. Applied to the pooled counts, the ranges would be .360–.500 and .334–.509. Allow up to twofold differences in observation odds for each event and they expand to .088–.667 and .044–.674. With fourfold differences both permit zero. For observed share *p*, we used *p*/[*p* + R(1−*p*)] through R*p*/[R*p* + 1−*p*]. These are illustrations, **not confidence limits or estimated A2 fractions**. Sampling error, alternative paths and tissue heterogeneity weaken the interpretation further.

### An exploratory day-14 contrast

The short direct exit accounted for **11/15 vs 3/11** specified exits in denervated vs contralateral WT vehicle muscle in SRP219834. Six of seven and three of eight libraries provided a positive count. Dropping any one library leaves the respective shares at .667–.909 and .200–.333. Among libraries with any specified exit the mean shares were .819 and .286. Earlier incoming counts were 10/11 and 11/15. This was noticed after opening the second study.

The day-14 contrast in SRP196460 points the same way, **3/5 vs 1/5**, with 8/8 vs 4/6 earlier incoming. But only two libraries on each side had an informative exit, and a single library supplies all three denervated short events. Delete that one and the direction reverses. Day 1 gives 5/8 vs 8/11. Day zero already gives 3/4 vs 1/3. There is no credible treatment estimate from these counts. Individual hits are not independent animals. The apparent agreement at one selected time point should not drive a mechanistic conclusion.

**Impact 5/10 for assay choice, 2/10 for the timing lead.** High confidence in the annotation issue and counted reads. Low confidence in a biological shift. Potential **7/10** for a change in active ligand if an intact transcript, its specific product and receptor-dependent effects recur together in disease tissue. First check reads spanning both junctions in independent muscle samples and retain incomplete transcripts as a separate category. This still leaves secretion, cleavage and receptor engagement open.

## Replay

Python 3.12, pandas, NumPy, SciPy, threadpoolctl, requests. Run here. Use [inputs and SHA-256](sources.json), plus [training and control acquisition](../../muscle/acquire.py). The mm10 annotation digest is in [reference.py](reference.py). Current portal records can change. Verify accession versions before replacing a changed input.

```sh
set -e
python -B ../../muscle/acquire.py series dn mddn sev136627 sev136627md
python -B reference.py inputs results --fetch
python -B segments.py inputs series results
python -B position.py inputs series results --fetch
```

[Translation and coordinates](reference.py) · [Sparse junctions, omission analysis and exon sums](segments.py) · [Position controls](position.py). The last script imports [a common reference loader](molecules.py), requiring pyahocorasick 2.2.0. It downloads only the reference cDNA for this step. Reference and group analyses were replayed with an explicit check of run IDs after rail-ID matching. The checks produced byte-identical coordinates, exon, junction and bounds tables. Counts for all time, intervention and control arms are generated, including zeroes.
