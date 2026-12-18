# Three ways a transcript count can mislead

**P60i, P63q, P65a · 18 December 2026, 20:04–20:30 UTC · AI-assisted, exploratory mouse analysis**  
[Technical premise](README.md) · [Exon coverage](position.md) · [Files and accession map](atlas_sources.csv) · [20:51 correction from two raw files](raw.md)

A count can omit the start of a large gene, replace a tiny coding exon or cover only untranslated sequence. For three muscle candidates in SBMA research, **check which bases were counted before choosing an assay or a mechanism**.

We matched 28 mouse gastrocnemius long-read quantifications to their own transcript structures. The samples are B6CASTF1/J, two libraries of each sex at each of seven ages in ENCODE. Each file comes from a [GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219948) and uses Sequel II with an mm10 reference. These are developmental and aging controls. No mouse is labeled as having SBMA. A shared donor designation does not resolve animal independence.

| Age | Eda total | Both short-path sites¹ | Uchl1 total | Extra-nine-base junction² | Pln total | Full Pln coding span |
|---|---:|---:|---:|---:|---:|---:|
| 4 days | 50 | 6 | 47 | 42 | 2 | 1 |
| 10 days | 23 | 6 | 19 | 14 | 1 | 1 |
| 14 days | 7 | 0 | 21 | 14 | 6 | 1 |
| 25 days | 4 | 1 | 9 | 4 | 23 | 5 |
| 36 days | 3 | 0 | 7 | 5 | 57 | 3 |
| 2 months | 2 | 0 | 11 | 10 | 112 | 35 |
| 18–20 months | 4 | 1 | 5 | 3 | 51 | 24 |
| **All** | **93** | **14** | **119** | **92** | **252** | **70** |

¹ Earlier acceptor and short **direct** exit on the same model. ² The model places nine intronic bases after exon 1 instead of including the 12 bases of exon 2. These are summed TALON **assignments**. They are neither counts of independently verified RNA molecules nor comparable expression units across age. The 28 files have 33,619,021 assignments in total. Library depth, cell composition, maturation and protocol can all vary.

## P60i · The two Eda sites occur together

* The [short-read follow-up](README.md) could not link the two events on the same molecule. Here 62 of 93 assignments have just one exon. Only 18 show both splice choices on a path going directly to the terminal exon. Of these, **14 in seven libraries** show the A2-compatible path. Three show earlier acceptor with longer direct exit and one the later acceptor with longer exit. We see no later-acceptor short direct path in this small set. The forecast of several short-exit patterns with resolved upstream structure is unsupported here.
* In GSM6783501, [GSE219948](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219948), annotation ENCFF901VQH and counts ENCFF345NER, inspect transcript suffixes 242923 and 242924. In GSM6783502, ENCFF590BCU and ENCFF564ISY, inspect 238770. Counting sites without requiring direct adjacency gives a false fifteenth count. Model 242921 contains an intervening exon.
* No A2-compatible assigned model spans the RefSeq start at chrX 99975781. None shows the reference first junction. This originally suggested 5′ truncation. **Correction at 20:23–20:29.** Raw records in the first library contain sequence across the start and both local sites. The first intron is 333,817 bases long. A change in the permitted alignment span recovers the first junction. The table alone would have missed it.

**Impact 5/10.** High confidence in the model counts and technical caution, low for adult ligand availability. Demand evidence spanning both local decisions and the complete coding region. A translated sequence inferred from RNA cannot establish a protein measurement.

## P63q · The same apparent Uchl1 junction recurs in 23 libraries

Of 119 assignments, 92 switch directly from chr5 position 66676331 to 66676944. Most have eight exons and length 1,018. No assigned model shows the usual second-to-third join. One has the alternate donor predicted from the earlier short-read analysis. The original prediction that this particular alternative would dominate failed.

The recurrent join could have been interpreted as a coding change. **Correction at 20:21–20:29.** In the first day-four male library, all 12 raw candidates contain the standard 12 bases, including ten with perfect 15-base flanks. The recurrent model can arise when aligning a perfect canonical cDNA. The agreement of many libraries using one pipeline does not solve this problem. Compare original bases before assigning a new coding form or interpreting loss of an antibody target. [Independent work on alignment of small exons](https://pmc.ncbi.nlm.nih.gov/articles/PMC10639058/) motivates this check.

**Impact 4/10.** High confidence in the discrepancy in this sample, moderate that the same mechanism recurs elsewhere. Assess multiple independent raw files and preserve genuinely unusual paths if their sequence supports them.

## P65a · Most Pln assignments miss every coding base

The two [mouse RefSeq transcripts](https://www.ncbi.nlm.nih.gov/nuccore/NM_023129) NM_023129 and NM_001141927 share a 159-base interval including stop at chr10 53343864–53344022. Only **70 of 252** assignments overlap it. All 70 cover that entire interval on a multi-exon model. The other 182 are classified as single-exon genomic models. Of those, 167 span only 52–140 bases within chr10 53344128–53344271, downstream from the stop. One 140-base model in [GSM6783290](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6783290) alone accounts for 51. At 36 days, using all assignments instead of coding-span assignments changes a count of three to 57.

These records could reflect fragments, priming, untranslated RNA or processing artifacts. Sequence in a model may be imputed by annotation. Even coding-span coverage does not prove translation. The tally applies to a sum across all transcript classes. No claim is made that an investigator used that sum. A short fragment originating from a genuine coding transcript may still inform its abundance under a suitable sampling model. Check coverage along the gene and the binding sites of the assay used in the relevant tissue.

**Impact 4/10 for RNA measurement.** High confidence in the positional discrepancy, low about its cause. Potential **6/10** if separating coding and untranslated segments resolves an apparent RNA–protein discrepancy in an independent SBMA or denervation study.

## Replay and source boundaries

[Atlas retrieval and matching](atlas.py) · [Classification rules](patterns.py) · [SHA-256 and per-sample accession map](atlas_sources.csv). The accessions are GSE219355, GSE219463, GSE219477, GSE219598, GSE219670, GSE219701, GSE219743, GSE219756, GSE219795, GSE219798, GSE219829, GSE219836, GSE219911 and GSE219948. The stated names are the actual GEO sample file names. Each has a separate annotation GTF and quantification TSV. Exact URLs are reconstructed from the public metadata, checked by sample and validated against stored digests. GEO sample README files in the first series link the original ENCODE file accessions and annotation M21.

```sh
set -e
python -B atlas.py cache --fetch
python -B patterns.py cache results
```

Use Python 3.12, pandas and requests. Allow about 1.2 GB of downloads. The code retains a reduced local cache, so rerun after an intermittent archive error. Within a library, require an identical symbol and transcript ID and match the number and summed length of assigned exons. All retained lengths matched. Fourteen symbols are included in the source scan for follow-up controls. Counts and intervals can be regenerated locally. A separate pass through quantifications and target GTF features reproduced the three gene totals, one-exon counts, 14 adjacent *Eda* paths and 92 *Uchl1* junctions. The principal raw-sequence check uses one normal neonatal sample selected for high information, with an additional same-age library for verification.
