# X05 · How far does the RNA concern travel?

**18 December 2026, 03:41–04:08 UTC · AI-assisted, preliminary citation check**  
[Primary paper](https://doi.org/10.1038/s41467-023-36186-9) · [Archive issue](../muscle/M05.md) · [Independent mouse outcome analyses](README.md)

**No identified reanalysis of the disputed 674-gene list in the 11 accessible full texts reviewed.** One review does repeat a general claim of transcriptional rescue. The most direct decision is still what evidence to accept from the source paper itself. A negative search cannot exclude downstream reliance.

At 03:41, after finding the RNA discrepancy, we predicted fewer than three later studies would reuse the contrasts as data and that independent phenotypic evidence would remain. Only a subset of texts was available. The first prediction remains incompletely tested. [X06–07](README.md) address the second. An earlier search for article updates was already available.

## Search and inspection

On the day of this check, [Europe PMC citations](https://europepmc.org/article/MED/36746939#citedby) returned 22 records, [OpenAlex](https://openalex.org/W4319298561) 24, [OpenCitations](https://api.opencitations.net/index/v2/citations/doi:10.1038/s41467-023-36186-9) 26 and [Semantic Scholar](https://api.semanticscholar.org/graph/v1/paper/DOI:10.1038/s41467-023-36186-9/citations) 20. The [crosswalk](results/citations.csv) resolves them to 26 DOIs after matching two PMID-only records. It retains preprints, later articles and overlapping book records separately. These are records, not replication studies. [An exact accession search](https://europepmc.org/search?query=%22GSE193539%22) found the original report alone. An auxiliary query combining 674, SBMA and PRMT6 missed even the paper and was discarded. The [Crossref record](https://api.crossref.org/works/10.1038/s41467-023-36186-9) and targeted Europe PMC title/DOI check did not identify a correction at inspection.

We inspected citation paragraphs in the 11 accessible PMC texts below. The references specify the citation to Prakasam et al. The assessment distinguishes a citation to a phenotype or mechanism from importing counts, sample assignments or a list of genes. Supplemental workbooks and unindexed datasets were outside this citation check.

| PMC full text and reference | Use observed |
|---|---|
| [10525691, ref. 120](https://pmc.ncbi.nlm.nih.gov/articles/PMC10525691/) | Review describes transcriptional rescue, coordination, strength and three markers. The three named markers have separate PCR evidence. The broader RNA claim warrants qualification. |
| [11888889, ref. 135](https://pmc.ncbi.nlm.nih.gov/articles/PMC11888889/) | Review cites amelioration of mouse phenotype. |
| [12273273, ref. 153](https://pmc.ncbi.nlm.nih.gov/articles/PMC12273273/) | Review discusses AR activity and disease manifestations. |
| [11260106, ref. 31](https://pmc.ncbi.nlm.nih.gov/articles/PMC11260106/) | Cites several sources on altered transcription, investigates neurite loss separately. |
| [13669589, ref. 21](https://pmc.ncbi.nlm.nih.gov/articles/PMC13669589/) | AR isoform study cites mechanistic background, a laboratory method and fly models. |
| [11053113, ref. 39](https://pmc.ncbi.nlm.nih.gov/articles/PMC11053113/) | Discusses AR interaction. Independent muscle LSD1 data raised a separate question. |
| [12036297, ref. 22](https://pmc.ncbi.nlm.nih.gov/articles/PMC12036297/) | Discusses PRMT6 expression. Table 2’s intergenic association with lean mass was in a female subgroup with replication P=.66. No direct human confirmation of the mechanism. |
| [10954715, ref. 38](https://pmc.ncbi.nlm.nih.gov/articles/PMC10954715/) | Cites PRMT6–KDM1A interaction in a discussion of adipocyte differentiation. |
| [12217761, ref. 38](https://pmc.ncbi.nlm.nih.gov/articles/PMC12217761/) | Cites dysregulation of LSD1 in neuromuscular disease. |
| [12264849, ref. 11](https://pmc.ncbi.nlm.nih.gov/articles/PMC12264849/) | Example of an earlier delivery approach. |
| [10188996, ref. 36](https://pmc.ncbi.nlm.nih.gov/articles/PMC10188996/) | Citation in an unrelated discussion of oncology trials. The SBMA results do not themselves establish that clinical claim. |

**Impact 3/10.** High confidence in the listed contexts. Low confidence about material outside them. Before generalizing this finding, check the 15 remaining DOI records, particularly relevant reviews, and search datasets for direct reuse without formal citation. The appropriate scope today is the individual RNA comparison and the claims that specifically rely on it.

Run `python -B citation_check.py cache new` with Beautiful Soup and lxml. The [script](citation_check.py) requests public indexes and JATS files into a temporary local cache you specify. It counts direct reference tags and literal mentions only. Manual context review is necessary and citation ranges can omit intermediate tags. Services may require credentials, apply rate limits or update their results. [Full-text digests and matched reference tags](results/texts.csv).
