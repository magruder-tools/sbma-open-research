# Do untranslated Pln fragments explain a denervation result?

**P65e · 18 December 2026, 20:18–20:32 UTC · AI-assisted preliminary follow-up**  
[Why we checked](../../ligand/segments/atlas.md) · [Original normalization and assembly audit](README.md) · [Sequencing groups](raw.md)

**The proposed explanation failed in two ways.** Most *Pln* assignments in a developmental mouse long-read series missed all coding bases. We thought similar fragments might exaggerate the RNA elevation in a separate injury experiment or distort a published assay. First, the signal over the short-fragment region is actually lower than over the coding region in each group in GSE253469. Second, those short fragments lack a necessary binding site for the published assay.

## What the assay can detect

[Komatsu et al., PMID 30806861](https://pubmed.ncbi.nlm.nih.gov/30806861/) studied mouse tibialis anterior. In the [institutional manuscript](https://soar-ir.repo.nii.ac.jp/records/20755), file 13MH019C_ronbun.pdf, page 7 and Fig 4D, we checked the *Pln* qPCR primers used with *Gapdh*. The first maps to coding sequence, the second to downstream untranslated sequence. In mm10 the corresponding sites on chr10 span 53343969–53343989 and 53344194–53344216. The two together cover an expected interval of 248 bases within the last exon. This does not demonstrate which templates were amplified or rule out other genomic matches. We matched against the relevant local sequence. Neither site placement nor bulk RNA coverage identifies absolute protein abundance.

## Check in a different muscle

We predicted localized over-representation downstream of the stop in the twelve [GSE253469](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253469) coverage files. These are gastrocnemius samples with a right sciatic lesion and a contralateral left comparator at two weeks. Three libraries per cell. The [coordinate audit](README.md#p63j--which-genome-do-the-tracks-describe) favors mm9. We confirmed that all 8,370 bases in the local [mm9](https://api.genome.ucsc.edu/getData/sequence?genome=mm9;chrom=chr10;start=53057436;end=53065806) and [mm10](https://api.genome.ucsc.edu/getData/sequence?genome=mm10;chrom=chr10;start=53337630;end=53346000) windows agree. Subtract 280,194 from these one-based mm10 positions for the tracks.

| Mean signal per base | C57 left | C57 right | BALB left | BALB right |
|---|---:|---:|---:|---:|
| Coding interval plus stop, 53343864–53344022 | .708 | 3.261 | 1.587 | 4.256 |
| Short-model interval, 53344128–53344271 | .221 | 2.502 | .758 | 3.723 |
| Region covered by the primer pair | .709 | 3.496 | 1.920 | 5.242 |
| Remaining downstream sequence, 53344272–53345999 | .220 | .623 | .454 | .557 |

The covered bases can belong to different RNAs. The assay region is used as a coordinate comparison only. Coverage of 248 bases in aggregate does not reproduce a qPCR measurement. Mice, tissue, preparation and controls differ between the studies.

## The conclusion still depends on a denominator

Values below are right minus left mean log₂(signal + .01), with the corresponding change for a reference gene subtracted in the last three columns. Each pair is **C57 / BALB**. The local per-base calculation reproduced the earlier two-exon value for NM_023129 in all 12 libraries. *Ppia* was absent in the matched reference set.

| Pln window | Unadjusted | vs Gapdh | vs Hprt | vs Atp2a2 |
|---|---:|---:|---:|---:|
| NM_023129 exons | +1.58 / +.81 | +2.77 / +2.32 | −.70 / −1.56 | −1.99 / +.66 |
| Coding interval | +3.35 / +1.30 | +4.53 / +2.81 | +1.06 / −1.07 | −.23 / +1.14 |
| Primer pair interval | +2.42 / +1.38 | +3.60 / +2.89 | +.13 / −.99 | −1.16 / +1.23 |

One C57 left library has zero coverage across the coding interval. For C57 the coding change shrinks to +1.47 with offset .5 and the comparison to *Hprt* turns negative. For the primer interval, unadjusted changes remain positive even at zero offset (+2.45 / +1.39). At .01, removing one library at a time gives +1.79 to +3.17 and +.90 to +1.87. With *Hprt*, the corresponding ranges are −.52 to +.89 and −1.63 to −.34. Technical identifiers are confounded with strain in the sampled reads. There is no test of a strain mechanism here.

**Impact 4/10.** High confidence for these coordinates and relative sample values. Low confidence explaining disagreements across muscles. An SBMA laboratory could preserve separate estimates for the coding interval, untranslated regions and normalization controls. An assay comparing protein regulation with RNA should establish transcript integrity and cellular origin in the same specimen before interpreting an apparent disagreement.

## Reproduce

Run [the earlier track analysis](README.md#replay) first. From this directory, use the same inputs and the directory holding tr0.csv through tr11.csv. The track files can be re-read or downloaded again. Only local regions are cached during this step.

```sh
set -e
python -B windows.py inputs local --fetch
python -B site.py inputs local track_results results --fetch
```

[Window extraction](windows.py) · [Reference sequences](../splice/mouse.py) · [Aggregate comparisons](site.py). For the optional primer check install PyMuPDF and append `--paper path/to/13MH019C_ronbun.pdf` to the second command. The code checks the source digest. The manuscript and read data are not included.
