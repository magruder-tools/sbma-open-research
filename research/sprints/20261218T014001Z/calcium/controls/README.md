# The denominator can hide or reverse a phospholamban RNA change

**AI-assisted exploratory reanalysis · P63b, P63i, P63j · 18 Dec 2026, 19:06–19:40 UTC**  
[Earlier mouse comparisons](../mouse.md) · [SBMA treatment study](../trial/) · [Code and sources](#replay)

**Decision for an SBMA replication.** Report the raw normalization controls by group. Measure phospholamban (PLN) and sarcolipin (SLN) together with both pumps. In the same mouse samples, a rise in *Pln* per million reads can coexist with a fall relative to *Atp2a2*, which encodes SERCA2. Housekeeping genes can shift in opposite directions. These answer different biological questions.

## P63b · What does unchanged RNA mean?

[Komatsu et al.](https://pubmed.ncbi.nlm.nih.gov/30806861/), [institutional manuscript](https://soar-ir.repo.nii.ac.jp/records/20755), Methods and Figs 4D and 5B, compared **Pln relative to Gapdh** after denervation, then scaled to controls. Their striking divergence between RNA and protein deserves follow-up. A small ratio difference alone cannot establish stable RNA concentration. We had studied *Sln* and the pumps previously. After reading this paper we expected attenuation with *Gapdh* and a smaller *Pln* than *Sln* response in fast limb muscle. The additional denominators and contrasts are exploratory.

The entries below are denervated minus comparator means on log₂ scales, or the indicated disease or treatment contrast. A ratio column subtracts the log change of that reference from the log change of *Pln*. For sequencing we add .5 in the data set's own units before logging. Results without the offset follow below. Each row uses the same samples across columns. Units and population differ across rows.

| Mouse muscle and study | Groups | Pln | Pln/Gapdh | Pln/Hprt | Pln/Atp2a2 | Sln |
|---|---:|---:|---:|---:|---:|---:|
| Gastrocnemius day 7, [SRP196460](https://doi.org/10.1038/s41597-019-0185-4) | 4 pairs | −.99 | +.23 | −2.69 | −1.51 | +3.48 |
| Same study, day 14 | 4 pairs | −1.19 | −.14 | −3.16 | −1.67 | +6.63 |
| Gastrocnemius day 14, [GSE217576](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217576) | 3 / 3 | −.22 | +1.67 | −.96 | −1.98 | +6.77 |
| Gastrocnemius day 14, [GSE136627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627) | 7 / 8 | +.50 | +1.28 | −.41 | +.20 | +3.97 |
| Gastrocnemius day 14, [GSE62812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62812) array | 3 / 3 | +.11 | +.42 | −.82 | +.68 | +3.52 |
| Tibialis anterior day 21, [GSE217928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217928) | 4 / 4 | +2.13 | +2.51 | +.17 | −.52 | +7.89 |
| Whisker day 7, [GSE121590](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121590) | 3 pairs | +2.65 | +3.02 | +2.36 | +2.34 | −2.86 |
| Soleus day 3, [GSE58669](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE58669) | 2 / 2 | +2.01 | +2.76 | +.21 | +2.83 | −1.39 |
| AR113Q vs WT, 52 weeks, [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395) | 4 / 4 | +.78 | +1.23 | −.13 | −.96 | +4.81 |
| Antisense vs vehicle, same mutants by genotype and age | 4 / 4 | +.02 | −.46 | +.53 | +.90 | −.93 |
| AR100Q vs WT, month 2, [GSE221480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480) | 3 / 4 | +.41 | +1.58 | −.87 | −.55 | +4.41 |

* In SRP196460, tibial denervation day 14, *Pln* fell in four of four gastrocnemius pairs. The change per million was about **−56%**. With *Gapdh* the change was about **−9%**. Without any additive offset the changes were −58% and −12%. Median centering on each library's deviation across genes gave −1.21 log₂ with the .5 offset. The near-null ratio resembles the direction and size of the published TA plot. The tissue differs. This comparison neither reanalyzes the authors' PCR samples nor identifies the cause of their null.
* In AR113Q vs WT tibialis, at the primary offset *Pln* is higher in all 16 between-group orders, and *Pln/Atp2a2* is lower in all 16. Without the offset *Pln* changes +1.00, *Pln/Gapdh* +1.44, *Pln/Hprt* +.06 and *Pln/Atp2a2* −.76 with 15/16 orders lower. **Even the sign of the small Hprt-referenced result is unstable.** The 16 comparisons reuse eight mice. None establishes a within-fiber effect or a protein ratio. In the mutant treatment contrast, the common reference genes imply opposite shifts.
* In the whisker data, *Pln* rose in every pair as *Sln* fell in every pair at days 3 and 7. At day 7 in gastrocnemius, all four pairs went the other way for both genes. The whisker preparation includes other tissues. Soleus shows a similar split at day 3. Measuring only one regulator could misrepresent changes in the other. Nothing here estimates net calcium transport.

**Impact 5/10.** High confidence for these calculations and moderate confidence that single-reference normalization can materially mislead an SBMA experiment. Low confidence that it explains any particular paper. Separate total-muscle, per-unit RNA, per-fiber and per-pump questions. Preselect reference genes supported in this tissue and intervention, include an external calibration and measure activity in the same material. Composition, muscle sampled, injury, timing and technical mapping may change all reference ratios.

## P63i · A new two-strain challenge

We next predicted higher *Sln* and *Chrng*, a larger *Sln* change than *Pln* or *Atp2a1*, lower *Gapdh* and a more positive *Pln* change when divided by *Gapdh*. Sign of the unadjusted *Pln* change left open. [GSE253469](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253469) delivered all those directions. The [associated article](https://doi.org/10.1038/s41418-026-01738-1) lists this accession under Data availability with two others. We inspected the abstract, data statement, GEO sample records, both abundance tables and 12 genome tracks. The article's full analysis is unverified.

Use GSM8021180–91. Male mouse gastrocnemius two weeks after right sciatic nerve injury, right labeled atrophy vs left labeled healthy. The protocol mentions a sham group. These specific columns are labeled by side. Neither sham status for the left side nor one-to-one animal linkage is assumed. Three libraries per side in each strain. The sample Description fields resolve the table abbreviations, including BALB/c GL3 and GR3 corresponding to BGL4A and BGR4A. Data processing mentions four replicates, an mm10 alignment and unadjusted counts. Each table has three columns per side, a HOMER header naming mm9 with an RPKM option, and FPKM column labels. Use released units descriptively.

| Right minus left, log₂ | C57BL/6 | BALB/c |
|---|---:|---:|
| Sln | +12.23 | +10.48 |
| Pln | +.87 | +.54 |
| Gapdh | −1.23 | −1.51 |
| Hprt | +2.23 | +2.29 |
| Pln/Gapdh | +2.09 | +2.05 |
| Pln/Hprt | −1.36 | −1.75 |
| Atp2a1 | −1.44 | −1.47 |
| Atp2a2 | +3.50 | +.14 |
| Chrng | +8.10 | +7.48 |
| Uchl1 | +6.84 | +2.68 |

With .5 added, *Sln* exceeds *Pln* in **change** by 11.36 and 9.94 log₂ units. All nine right vs left differences in their log ratio per strain have this sign. Without offsets the respective changes in *Pln* are +1.61 and +.83, much more sensitive to low values. Neither strain has perfect ordering for *Pln* itself. Differences between strains in the *Atp2a2* and *Uchl1* responses deserve more scrutiny, including which region of muscle was sampled. **Impact 4/10.** Moderate confidence for RNA direction, low for generality. This challenges a universal fall in *Pln*. Keep small-group and baseline effects explicit.

## P63j · Which genome do the tracks describe?

Before inspecting the tracks we predicted strong agreement at one coordinate system. [UCSC mm9](https://hgdownload.soe.ucsc.edu/goldenPath/mm9/database/refGene.txt.gz) and [mm10](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz) RefGene tables map representative accessions to exons. Both expression files have 25,094 unique first annotation names. Exclude 1,517 names for which at least one metadata field differs between files, including 1,464 different transcript IDs. Of 23,113 rows mapping to a unique locus in each build, **22,794** table intervals match mm9 vs **480** matching mm10, allowing a one-based table start. A row can match both.

* Hold out all 21 biological targets. For 20,538 other genes whose two intervals are on the same conventional chromosome but ≥1 kb apart, integrate each BedGraph over the exons and divide by covered reference exon length including zero signal. Spearman correlation with the corresponding expression column was **.987–.997 for mm9 vs .155–.199 for mm10** across all 12. The released coordinates strongly support mm9. This cannot identify the original aligner, any intermediate conversion or the build of other accessions.
* On mm9, compare right-minus-left changes using log₂(x + .01) for nontarget genes above one deposited unit in every library of that strain. Correlations .9989 (8,314 genes) and .9990 (8,647 genes). Without offsets, exonic signal gives *Sln* +12.93 and +10.67, *Gapdh* −1.19 and −1.51, *Pln* +1.62 and +.82. *Ppia* lacks a unique map in both builds. Coverage and expression can come from the same reads. Agreement checks location and broad scale only. It cannot resolve cross-mapping, pseudogenes, strain bias or the absolute amount of any RNA.

**Impact 4/10.** High confidence for reusing this particular mouse resource. Verify coordinates before extracting any regions or combining with an annotation. Request a library and reference manifest for cross-strain inference.

## Replay

Run in this directory within the full sprint tree using the [transfer environment](../../ligand/transfer-methods.md) and R 4.5. [Input and pairing checks](../mouse.md) · [Treatment and library definitions](../../muscle/METHODS.md) · [Day series](../../muscle/M09bc-methods.md) · [Probe and TPM mapping](../../ligand/tissue-methods.md). The first three commands are for P63b. Only the final three are needed for P63i,j. Keep all source and temporary data outside version control.

```sh
set -e
python -B ../../muscle/acquire.py cache training test meta control severity ext extmeta transfer
python -B ../muscles.py inputs cache previous all --fetch
python -B denominators.py inputs cache results --old
python -B tracks.py inputs results --fetch
python -B denominators.py inputs cache results --tracks
Rscript independent.R inputs cache results
```

[Track integration](tracks.py) checks input hashes, headers, boundaries and a base-by-base unit test. The 12 tracks total about 550 MB compressed, streamed one at a time unless cached locally as track0.gz to track11.gz. After an interrupted transfer `--start N` resumes at zero-based library N. Use the same verified inputs and results directory. [Denominators](denominators.py) reports individual or paired deletion extrema, all pairings if animal linkage is uncertain, and alternative offsets where applicable. Here “unchanged” labels the original scale. “med” subtracts the within-sample median gene deviation from each gene's mean. “M09” in method names refers to the earlier analysis. The recount3 release for these mice is M023.

There are 4,618 rows in past.csv (32 primary comparison-by-method entries, many reused specimens) and 466 in day14.csv. Rows include transformations, omitted-observation summaries and varied references. We exclude zero observations from unshifted log comparisons by omitting the whole gene for that contrast. For the array the deposited intensities are logged without offsets. The two annotation schemes do not both recover Gapdh. [Separate R check](independent.R) reproduces 98 SRP196460 and 84 GSE253469 comparisons from the original matrices. The first Python development pass checked column labels instead of the row index and produced no prior contrasts. After repair all 637 overlapping primary gene changes agreed with the earlier run. Repeated downloads or calculations are checks on the same evidence. No confirmatory P values follow from this screening.
