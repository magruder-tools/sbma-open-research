# The missing start of Eda and the missing exon of Uchl1

**P60i,j and P63q,r · 18 December 2026 · AI-assisted preliminary technical finding**  
[The original annotation discrepancy](atlas.md) · [Which two Eda sites matter?](README.md) · [Uchl1 short reads](position.md)

**One deposited mouse muscle RNA record contains the exact coding sequence for EDA-A2.** It comes from normal four-day gastrocnemius. None of the corresponding A2-compatible transcript models included the reference start. A 333,817-base intron can split a real RNA into shorter alignments. At *Uchl1*, the opposite size problem produced a remarkably reproducible wrong call, even on a perfect reference transcript.

![Targeted realignment of Eda and Uchl1 records](joins.svg)

## What changed

**P60i · 20:18 → 20:23–20:25 → 20:51 UTC.** The assigned models suggested a truncated form. In the first raw file we found four exact matches spanning the A2-defining segment with 20 bases on each side. We predicted at least one near-complete coding match before scoring the entire coding sequence. We found two, with one substitution each. One translates exactly to the 389 residues of [NP_001171408.1](https://www.ncbi.nlm.nih.gov/protein/NP_001171408.1) and [O54693-2](https://www.uniprot.org/uniprotkb/O54693/entry) followed by stop. In the second file a 4,911-base record contains the **exact** [NM_001177937.1](https://www.ncbi.nlm.nih.gov/nuccore/NM_001177937.1) coding sequence at bases 141–1310 inclusive, verified by direct substring search. No assembly or junction guidance is needed for that observation.

| Check | [SRR22522093](https://www.ebi.ac.uk/ena/browser/view/SRR22522093) | [SRR22522095](https://www.ebi.ac.uk/ena/browser/view/SRR22522095) |
|---|---:|---:|
| Deposited Eda assignments, all forms | 7 | 17 |
| Earlier acceptor and short direct exit, assigned | 2 | 2 |
| Of these, with reference start | 0 | 0 |
| Exact local A1 / A2 / A3 with 20-base flanks, raw | 1 / 4 / 0 | 2 / 2 / 1 |
| A2 coding span within three edits, raw | 2 | 4 |
| Exact A2 coding span, raw | 0 | 1 |
| Predicted exact A2 protein among the six close matches | 1 | 1 |

**Two different filters.** Exact local and near-complete coding sets overlap partially. Each of the six coding candidates contains the first junction with exact 20-base flanks. For all six, the closest of the nine [mouse RefSeq RNAs](sources.json) is A2 when aligning the complete reference to the record. Other forms cost at least six more edits. Reversing the comparison, the 4,911-base record fits the long A2 reference with seven edits when free reference ends are allowed. Between 89% and 98% of each candidate's overlapping 40-base strings appear exactly in A2. These checks weigh against an unrelated fusion over a large part of the record. Template switching, library amplification, sequencing errors and incomplete ends remain possible. The three-edit cutoff is an exploratory comparison of closely matching records.

**Use in SBMA research — 5/10.** High confidence that the coding string exists in this archive and that absence from a standard annotation is uninformative here. Low confidence about adult diseased muscle. Neither a translation calculated from RNA nor a nearby ligand response identifies a secreted, active product. This material may contain several cell types. Skin or other tissue carryover cannot be excluded. The samples come from one study, potentially including pooled material. A tissue-specific claim needs other tissues and cellular localization. **Potential 7/10** if a validated product, a receptor-dependent response and the complete coding path co-occur in adult disease material independently of injury and repair.

## Two settings on the same records

**P60j · predicted at 20:26 UTC.** We proposed that the first intron exceeded an alignment limit before remapping. A public ENCODE pipeline revision available before the GEO release specifies [minimap2 2.15](https://github.com/ENCODE-DCC/long-read-rna-pipeline/blob/d20f9e6886be2438c7a4d693784016b185a4a3a1/Dockerfile#L35-L38) and [the PacBio splice options](https://github.com/ENCODE-DCC/long-read-rna-pipeline/blob/d20f9e6886be2438c7a4d693784016b185a4a3a1/long-read-rna-pipeline.wdl#L294-L300). The [2.15 preset](https://github.com/lh3/minimap2/blob/c404f49569fa2d606b652418ffa4b9743bcaf641/options.c#L122-L126) uses a 200,000-base limit. The first reference join is chrX 99976176 → 100309994, mm10.

With 2.15-r905 and 2.27-r1193, all six have split alignments at the default or 100 kb. In every case the two A2 decisions align together but the first join is missing. With 500 kb the first join and both local decisions occur together on **6/6**. The same change works for perfect A2, without converting either A1 or A3 to the A2 pattern. Increasing the limit could also admit erroneous distant joins in a whole genome. This is a two-locus test. We cannot verify the exact configuration or reproduce the original processing history from these data alone.

**5/10 for assay and pipeline decisions.** High confidence in the controlled contrast. Ask for explicit coverage of the start and both variable sites, then compare the original bases. Verify against whole-genome decoys before assigning ambiguous records.

## The small exon

**P63q,r · 20:21–20:29 and 20:51 UTC.** [NM_011670](https://www.ncbi.nlm.nih.gov/nuccore/NM_011670) uses 12 bases at chr5 66676436–66676447. An alternative model extends exon 1 by nine bases, then jumps to exon 3. That structure accounts for 92 assignments in 23 libraries. In the two inspected files the deposited counts are **12 and 11**. The counts with a canonical exon 2 to 3 join are zero.

* Across the two raw files we found **25 candidate records**. With 30 flanking bases on each side, 16 contain the canonical bridge exactly, zero the nine-base alternative and zero a precise deletion. The selection screen necessarily captures all three exact strings with these flanks. With 15 bases, 19 contain the canonical bridge exactly. A shorter alternative match could have escaped selection.
* For **23/25** candidates the usual bridge is closer than either alternative with 15, 20 or 30 flanking bases. The second file contains a 391-base fragment and a 1,511-base record. Aligning the latter to the usual transcript costs 400 edits. Allow retention of the 496-base second intron and it costs 17. Deposited transcript suffix 209683 shows that same topology.
* Without guidance **both programs call the nine-base alternative in 12 and 11**. They even call it on error-free standard cDNA. With ordinary Uchl1 junction guidance, 2.27 recovers the usual bridge in 12 and 11, preserving constructed alternative and deletion controls. Increasing the match bonus to 30 converts both of those controls to the standard path. Guidance alone is a poor truth standard. The agreement with deposited counts is aggregate. We did not link individual assigned records to alignments.

**4/10 for interpreting UCHL1 assays, moderate confidence in extension across the atlas.** The [microexon literature](https://pmc.ncbi.nlm.nih.gov/articles/PMC10639058/) makes this a plausible failure mode. A group choosing an epitope or proposing a different protein should require direct bases in disease muscle. The test does not exclude other *Uchl1* products, including the alternative first donor in short reads.

## Provenance and replay

We inspected [GSE219948](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE219948), its GEO sample readmes, two TALON pairs and [NCBI SRA experiment records](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=25529293,25529292&retmode=xml). Within each experiment we used the smaller run with a FASTQ source file. The other runs, SRR22522092 and SRR22522094, have BAM source files and more than 116 million spots each. We did not download them.

| Sample | Experiment and original FASTQ | All records / bases in ENA representation | ENA compressed MD5 |
|---|---|---:|---|
| GSM6783501 | [SRX18486361](https://www.ebi.ac.uk/ena/browser/view/SRX18486361) · ENCFF069POP | 1,175,872 / 2,340,249,257 | `b70a0f204aeb76375e2a5627feba7767` |
| GSM6783502 | [SRX18486362](https://www.ebi.ac.uk/ena/browser/view/SRX18486362) · ENCFF798HCT | 1,152,156 / 2,628,198,460 | `60e32b69b41a5c45c19def50e92a9a5b` |

The first file has circular consensus identifiers. An initial assumption that the second would too failed. It has sequential identifiers. The second file was fetched twice, with the same compressed SHA-256. Both files have ENA names ending in `_subreads.fastq.gz`. The file name by itself does not establish molecule type. Direct ENCODE provenance pages were unavailable.

Start with the [reference files](README.md#replay) and [atlas inputs](atlas.md#replay-and-source-boundaries) in one cache folder. Use Python 3.12, pandas, NumPy, requests, pyahocorasick 2.2.0 and edlib 1.3.9.post1. Build [minimap2 v2.15](https://github.com/lh3/minimap2/tree/c404f49569fa2d606b652418ffa4b9743bcaf641) with make. We used [Debian 2.27](https://deb.debian.org/debian/pool/main/m/minimap2/minimap2_2.27+dfsg-1+b3_amd64.deb), package SHA-256 `4bb882d4960886b78cf2d24b2b8a099baa5e2c0628643a7104891ea54a6736c1`, for the second executable. From this directory, substitute paths to both binaries.

```sh
set -e
python -B reference.py cache results --fetch
python -B atlas.py cache --fetch
python -B molecules.py cache --fetch
python -B remap.py cache results /path/to/2.15/minimap2 /path/to/2.27/minimap2 --fetch
python -B evidence.py cache results
```

[Selection](molecules.py) requires ten matching 21-base windows for one gene and orientation using Ensembl mouse release 102 cDNA. Windows may overlap and are discriminating only between the targets and orientations. It retains 432 and 428 distinct *Eda* candidate records, many incidental. [Direct comparison](evidence.py) checks which exact signatures necessarily survive this screen. Edit distances use edlib HW with unpenalized target ends. The closest-match file has **one row per tested query–record match**, so the same record may appear under several queries. [Alignment check](remap.py) uses two local mm10 reference windows. FASTQ, read caches and alignments are not distributed.
