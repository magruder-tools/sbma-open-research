# Weak coverage of the first Uchl1 exon does not establish a short protein

**P63p · AI-assisted exploratory analysis · 18 December 2026, 19:50–20:16 UTC**  
[Reason for testing](../../calcium/controls/strain.md) · [Mouse studies and rerun](README.md#replay) · [Position controls](position.py)

An SBMA mouse study raises the possibility that *Uchl1* marks a muscle response to damage. In a separate surgical series we found a [large RNA contrast](../../calcium/controls/raw.md) on the injured side, but little evidence in the first two exons. [Kim et al., Fig 1 and Discussion](https://pmc.ncbi.nlm.nih.gov/articles/PMC4069018/) reported a UCH-L1 protein missing its first 11 residues in brain and cell-line work, with the missing segment corresponding to exon 1. Their discussion also considers alternative initiation. This prompted the following check. Neither RNA coverage nor splicing can determine the start of translation by itself.

### Do the first exons appear in other muscles after denervation?

We predicted better first-exon recovery, preservation of the overall induction and evidence for both conventional early splice junctions in two independent series. We used recount3 GENCODE M23 exon sums for ENSMUST00000031131.10, mouse chromosome 5. Per library divide exon coverage by exon width and total gene coverage and multiply by a billion. Average these values over the indicated day-14 gastrocnemius libraries. Units reflect relative representation of bases, not molecules.

| Region | SRP196460 denervated (4) | Control (4) | SRP219834 WT vehicle denervated (7) | Control (8) |
|---|---:|---:|---:|---:|
| First exon, 232 bases | 9.295 | .310 | 4.591 | .488 |
| Last 81 bases of exon 1 | 26.457 | .821 | 13.087 | 1.358 |
| Second exon, 12 bases | 8.154 | .812 | 7.809 | .544 |
| Exons 3 through 9 | 61.001 | 1.695 | 32.589 | 3.940 |

The 81-base subset is independently indexed because another transcript starts at 66676242 and has the same first-exon end. The leading 151 bases average only .089 and .033 in the two denervated groups. These data cannot separate the noncoding leader, alternative transcription starts and library bias. Duplicated coordinates were counted once after checking values agree. The rest of the gene is elevated regardless of this choice.

* Every denervated library in both groups has recorded junctions from exon 1 to 2 and exon 2 to 3. Totals are 143 and 21 versus 127 and 59 respectively. Exon 3 to 4 gives 1,581 and 467. See [recount3 inputs](sources.json), junction rows 552480, 552481, 552485 and 293843, 293844, 293846.
* A non-reference junction with intron 66676800–66676943 has 16 and 1 counts in these denervated groups. Junction counts have different detection opportunities, especially at a 12-base exon. They need not be proportional to RNA isoform frequency. Reads crossing one junction need not span its neighbor.

### Is the first exon unusually depleted?

Match a single mouse coding transcript per gene to the identical Ensembl release 102 transcript version, require agreement on summed exon lengths and at least four exons, then choose the longest eligible model. There are 16,665 eligible genes. Require average internal coverage ≥1 for controls. Compare first-exon mean coverage per base to the corresponding internal mean, excluding the first and last exons.

| Series | Uchl1 ratio | All eligible controls at or below | Closest 200 at or below | Closest 200 restricted to one annotated coding transcript |
|---|---:|---:|---:|---:|
| SRP196460 | .153 | 20.0% of 9,439 | 18.0% | 12.0% |
| SRP219834 | .124 | 13.1% of 9,467 | 13.5% | 3.0% |

Controls are nearest in Euclidean distance using log₂ ratios of transcript length, first exon length, internal abundance and the difference in first exon GC divided by .10. *Uchl1* has a 1,177-base transcript and 59.9% GC in exon 1. The matched medians for length were about 1,390 bases. The predicted attenuation with matching did not consistently materialize. Excluding exon 2 from the internal reference yields 17% and 14% among the closest 200. Using the final exon as reference gives 18% and 15.5%. These percentiles describe the selected genes, with many correlated controls, possible tissue-specific starts and residual imbalance. They do not test a prespecified significance threshold.

**Impact 3/10, potential 6/10.** High confidence in the pattern. Low confidence it is a distinct RNA product. For a laboratory comparing N-terminal and internal UCH-L1 signals, first check whether the sequence placed at exon 2 is supported by original spanning reads. To infer a different protein would also require discriminating protein evidence in comparable muscle. These studies have no such measurement.
