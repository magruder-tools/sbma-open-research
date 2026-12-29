# Reference, protein and human tissue checks

[Findings](README.md) · [Protein](protein.md) · [Human junctions](tissues.md) · [Input links, byte sizes and SHA-256](sources.tsv)

## Reproduce

Keep the sibling muscle folder for its checked input reader. Use a clean, private cache for the original public files and a separate new output directory. Run from this directory with Python 3.12, NumPy, pandas, openpyxl and xlrd. The [scripts](replay.sh) verify input sizes and hashes and compare outputs byte-for-byte. Some inputs are large or updated in place. If a remote resource changes, do not suppress the checks. Compare the new release separately. Counts tables from GTEx and metadata are used locally to make aggregate summaries. No individual-level output or raw metadata is distributed here.

```sh
bash replay.sh /tmp/receptor-sources /tmp/receptor-replay
```

## Protein and coding annotations

* [identity.py](identity.py) checks the text of UniProt version 311, the displayed full sequence, the human isoform FASTA, the alternative sequence release and both versioned RefSeq protein records. NCBI Entrez protein lengths were an additional check. The local summary client lacked its shared link-mapping library. Citations use the independently retrieved primary records. Ensembl REST support was also incomplete. Direct archived release files were used for version comparisons throughout.
* Compare the candidate to all human AR protein entries in Ensembl release 113. Use native GRCm39 mouse only as a sequence reference. Index positions from one. Use the first three theoretical tryptic ends following the internal methionine, K or R except immediately before P. Test exact identity, the I/L-equivalent version and loss of the starting M as a sensitivity analysis, without assuming it is normally removed. Search the complete corresponding Ensembl peptide catalogue for each. An ordinary tryptic boundary is distinct from cleavage that happened before analytical digestion. Sequence uniqueness is conditional on reference coverage. A zero common suffix in the table means the last residues differ.
* [history.py](history.py) checks the record features and exact containment of the .2 RNA. The two 60-base windows span each relevant RefSeq exon junction with 30 bases on either side. A center denotes the final position before the intron. Check coding-region identity including the stop. Compare the 69-base annotated repeat feature and the complete first exon separately. Containment establishes ambiguity, without assuming that all transcripts are expressed together. Release 95 is a historical snapshot, with no inference about the specific index used by the paper.
* [catalogue.py](catalogue.py) joins all MET-tagged entries in Tables S2 and S3 to S1 and checks the table identifiers and collapsed sequences separately. A parent refers to a non-MET accession with the isoform suffix removed. This is a coarse measure of background measurement opportunity. S1 sequence length can differ from the length of a measured peptide. The 2023 screen checks names across both tables and equality of column E to the three possible prefixes, with and without the initial residue, in S1. The 2017 check in history.py uses entries in columns E, D, B, A of S1–S4, splitting comma-separated peptides and testing prefixes at least eight residues long. These later checks include any endpoint length. Counts refer to nonempty peptide rows, which may repeat sites and annotations. We checked context for [GTI-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC3443142/) and [TISdb](https://pmc.ncbi.nlm.nih.gov/articles/PMC3965020/). We could not verify an AR-specific start from those sources and did not score them as negative data.

## Tissue observations

Coordinates are on GRCh38 chromosome X. We used [UCSC RefSeq](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ncbiRefSeq;chrom=chrX;start=67542000;end=67740000), [GENCODE v39](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV39;chrom=chrX;start=67544020;end=67730619) and [v47](https://api.genome.ucsc.edu/getData/track?genome=hg38;track=wgEncodeGencodeCompV47;chrom=chrX;start=67544020;end=67730619) to check exon coordinates and model boundaries. The table uses the first and last intronic base, one-based on the positive strand. “Next” was added after the initial sample plan.

| Label | Intronic range | Meaning |
|---|---|---|
| incoming | 67,546,763–67,568,835 | First exon into 1b |
| plus3 | 67,546,763–67,568,838 | Nearby alternative acceptor, analyzed separately |
| outgoing | 67,569,023–67,643,255 | 1b into 2 |
| direct | 67,546,763–67,643,255 | First exon directly into 2 |
| next | 67,643,408–67,686,009 | 2 into 3 |

[Snaptron](https://snaptron.cs.jhu.edu/data.html) gtex and gtexv2 are called 1 and 2 in the outputs. [tissues.py](tissues.py) checks the published total, reported number of libraries, coordinate, strand and canonical splice motif and connects each numeric column to its tissue using the corresponding metadata. Absent calls are coded zero **reported**. For the full summaries, count libraries as listed, without deduplicating repeat samples or combining donations across tissues. any_in adds the two incoming choices. both is the minimum of that sum and outgoing support, a within-library co-detection summary. Its sum is not a count of linked molecules. In the matched tables, take only unique formatted keys, require exact tissue label agreement and count discordances in each direction. Most importantly, this is a reprocessing comparison of overlapping data. A release-level difference cannot be interpreted as biological progression.

[length.py](length.py) computes the count distribution for all overlapping junctions returned for each [selected window](length-plan.md), including those that extend past both ends. The restricted check requires the same coordinates and strand to occur in both lists. It does not restrict to paired samples. The upper limit of one billion is an open-ended final group in practice. The prediction used documentation recalled from memory before we checked the tagged source. Technical filters can remove noise or true weak signals. The analysis does not show which missing calls would be valid.

The portal endpoints return 54 tissue categories per transcript or junction. Blank means absent from the returned list, while zero is a reported median. In GTEx long-read v9, we examined annotated positive-strand exons starting from 67,540,000 to 67,740,000 in the filtered FLAIR GTF. We aligned the columns of two count tables by the same label, then checked the two common AR transcripts. We did not analyze raw long reads, allele-specific expression, disease status or differences by sex. See [Glinos et al.](https://doi.org/10.1038/s41586-022-05035-y) and the [GTEx portal](https://gtexportal.org/home/). Public tissue observations are attributed to the GTEx Consortium. Analysis date 29 December 2026.

## Capped RNA ends

The [CAGE analysis](caps.md) explains window definitions and sampling. The final replay step uses the separate [track manifest](caps.tsv).
