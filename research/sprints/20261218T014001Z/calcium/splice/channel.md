# What a 72-hour denervation control can establish

**P65h,j,k · 18 December 2026 · Preliminary AI-assisted reanalysis**  
[Developmental pump event](README.md) · [SBMA read prefixes](sbma.md) · [What happens to a small exon](../../ligand/segments/raw.md)

**Use a chronic comparator before attributing a muscle RNA pattern directly to expanded androgen receptor.** A classic SBMA experiment found altered *Clcn1* exon 7a splicing in knock-in mice, with no significant change after surgical denervation. The surgical test was at 72 hours. A separate time course shows little separation at that time and substantial **relative** enrichment at 90 days. This weakens extrapolation from the early control. The actual amount of abnormal mature message remains unknown.

![The late effect and the conflicting two-week result](channel.svg)

## What was tested before

[Yu et al., 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2737058/), Figs. 1, 2 and 4D, used hormone and repeat-length comparisons and a surgical control. Fig. 2 shows about 10% inclusion in WT vs nearly 30% in AR113Q proximal hindlimb muscle. Methods and Results specify 186 and 265 base products. We matched the semi-quantitative assay sites directly from the PDF to exon 6 and exon 8. In mm10, including chr6 42293444–42293522 gives exactly the extra 79 bases. A nearby three-base acceptor shift would change band length only slightly. The surgical study compared gastrocnemius after sciatic nerve transection at 72 hours. That early null remains credible.

[Miranda et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5217084/), Fig. 3C, give a particularly useful alternative in R6/2 Huntington mice. Inclusion in controls fell with age while the mutant group showed no detectable slope. Fig. 11A reports a small group difference in Q175 mice. A disease contrast can arise from a changing control and can occur outside SBMA.

## P65h · A prediction fails late

At 20:47 UTC we predicted little rise after injury based on the early experiment. We had seen sparse SBMA prefix counts. We had not examined these injury counts. Use the incoming junction to 7a divided by it plus the direct junctions to the downstream exon at the usual and ±3 base acceptors. Compute a percentage per library, then report its mean. Outgoing joins require separate verification.

| Day after tibial nerve lesion | Intact % | Cut % | Incoming counts, intact / cut | All competing choices including entry, intact / cut |
|---|---:|---:|---:|---:|
| 0 | 6.24 | 4.93 | 18 / 17 | 279 / 347 |
| 1 | 4.33 | 9.84 | 13 / 17 | 277 / 203 |
| 3 | 1.67 | .91 | 6 / 2 | 221 / 155 |
| 7 | 5.07 | 4.15 | 12 / 4 | 297 / 112 |
| 14 | 2.17 | 8.33 | 7 / 6 | 256 / 55 |
| 30 | 6.34 | 11.30 | 13 / 15 | 245 / 123 |
| 90 | 5.38 | 32.68 | 16 / 24 | 329 / 84 |

There is no smooth onset. Day 1 already separates in four of four pairs. Day 3 has very little informative coverage. At day 90 the 27.30-point difference remains +14.38 to +33.39 after omitting each suffix-matched pair. Pooling over libraries gives 4.86% and 28.57%. Using only the usual direct junction gives a 27.27-point mean difference. The denominator falls much more than the numerator rises.

In a [separate injury study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627), the two-week vehicle comparison points the other way, 6.33% intact and 4.89% after neurectomy. Two denervated intervention groups average 4.36% and 4.33%, close to 4.89%, despite the [clearer response of Atp2a1](README.md). An early change in one developmental event need not involve a broad reversion of the splicing program.

**Impact 5/10.** Moderate confidence in relevance to control selection. Low for a disease mechanism. Use the time course when choosing surgical specificity controls. Require comparable disease duration, tissue, denervation severity and a measure of mature splice products. An independent chronic study showing an increase in confirmed full-length 7a inclusion would strengthen the challenge to specificity. It would still leave other androgen-dependent effects open.

## P65j · Check the middle of the exon

The two junction matrices have 9,736 and 3,026 GC–AG rows respectively. Neither has a row at or within 19 bases of both ends of the usual **outgoing** 7a junction, a GC donor at 42293523 toward exon 7. A missing row cannot be interpreted as zero. In the [developmental long-read series](../../ligand/segments/atlas.md), 32 assignments have an incoming 7a junction. All 32 continue via that GC donor, 26 to the usual downstream acceptor. Five of 31 resolved day-four models have the entry, six of 198 at 18–20 months. The two sets of libraries differ.

At 20:59 we predicted relative enrichment across the exon itself. Divide coverage per base by total gene coverage in billions. Compare with the two nearest ordinary exons, 78 and 79 bases long. The 90-day signal over 7a actually **falls** from 3.22 to 2.66 in these units, while nearby exons fall from 25.63 to 8.54. Mean within-library ratios rise from 12.80 to 32.80 per 100. The four baseline pairs lean the other way.

A background control matters for immature RNA. We checked 90 individual recount3 BigWig tracks against six exon sums each, with all 540 exact. Subtract the mean of the two adjacent 79-base intron windows from coverage over 7a. Divide by average coverage per base over the neighboring exons as before. This differential can be negative. It is **not an estimate of percent spliced in**.

| Time | Mean local excess per 100, intact → cut | Difference | Range after dropping any pair under all pairings |
|---|---:|---:|---:|
| 3 days | 1.82 → .76 | −1.06 | −2.37 to +.62 |
| 14 days | 4.36 → 12.27 | +7.91 | +3.50 to +12.13 |
| 30 days | 5.81 → 11.92 | +6.10 | +4.57 to +7.62 |
| 90 days | 4.62 → 23.00 | +18.39 | +8.99 to +25.58 |

The late direction holds in all 12 suffix pairs. Across arbitrary pairing, at least three of four at days 14 and 90, and four of four at day 30. At day 90 using 20 or 158 bases gives +19.25 or +14.42 points. The background-subtracted signal alone changes from 1.09 to 1.82, but only three of four pairs agree. The zero-day difference is −2.21 points even after background subtraction. A uniform background shift cannot explain every result. Altered tissue composition, coverage shape, residual intronic RNA or disproportionate loss of the mature transcript could.

**The conflict survives background subtraction.** At two weeks the second study gives 5.59 intact vs 4.77 cut. The first study's corresponding intron background alone is 4.93 vs 8.38 per 100, compared with 1.59 vs 1.75 in the second. The first used male mice, a tibial lesion and stranded RiboZero. The second used female mice, sciatic neurectomy and stranded polyA selection. Differences cannot be attributed to any one factor.

**Impact 4/10.** High confidence in the positional contrast within the first series. Limited transfer to other protocols. A lab can report absolute, relative and local background measures together.

## P65k · A boundary without a junction count

At 21:04, after the interval check, we predicted sharp boundaries. For each library take the rise at the first base and drop after the last base. Slide the same 79-base window from −340 to +340 bases. In each study the annotated window has the unique largest **mean** rise and drop among all 681 positions. The overlapping shifts are a descriptive check, not a null distribution.

* The rise agrees exactly with incoming counts in 49/56 and 28/34 libraries, and within one in 55/56 and 34/34. Pearson correlations are .986 and .983.
* The drop is a different story. Summed drops are 299 and 170, versus 170 and 99 incoming. Correlations with entry are .44 and −.04. At 90 days summed drops are 30 intact vs 33 cut. Dividing both edges by neighboring exon coverage yields a stronger contrast, but the denominator still drives much of it.

**3/10 today.** High confidence in the coordinates. The right edge does not recover a reliable count of a particular connection. The strongest next check is direct evidence crossing both joins, including competing acceptors, in an independent chronic preparation. Read starts, ends, clipping and other transcripts affect these boundary values. All of the local checks reuse the original libraries.

## Sources and replay

[SRP196460 original study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6760191/), Methods, Fig. 1, Tables 3–9 and [Supplementary Table S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC6760191.1/41597_2019_185_MOESM1_ESM.pdf), all 56 sample labels. Four mice per time point and both legs, with common harvest age of five months. We infer pairings from the suffixes and vary all 24 pairings for the background checks. [GSE136627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627) sample titles, sex, treatment and extraction protocols, 34 libraries. We use group comparisons with unknown pairing. [recount3 sources](../../ligand/segments/sources.json) and [BigWig manifest](tracks.csv). Each vector SHA-256 is for chr6 42291501–42299325 in mm10, uncovered bases zero, little-endian signed 64-bit integers.

First run the [age and injury commands](README.md#replay). Add pyBigWig 0.3.30. A local sparse temporary file and HTTP range support are used. The optional final arguments to the first line, `--paper path/to/0020500.pdf`, check the primer sites with PyMuPDF using the [inspected PDF](https://europepmc.org/api/getPdf?pmcid=PMC2737058).

```sh
set -e
python -B channel.py cache series results
python -B body.py cache series results
python -B tracks.py cache series local --fetch
python -B neighbor.py cache series local results
python -B steps.py cache series local results
python -B chart.py results channel.svg
```

[Junctions](channel.py) · [Exon sums](body.py) · [Track retrieval](tracks.py) · [Flanks and pairings](neighbor.py) · [Boundaries](steps.py) · [Figure](chart.py). One secondary correction subtracts background from both the numerator and a slightly expanded denominator. At day 3 this has an undefined value and its contrast is omitted. No such denominator adjustment enters the main comparison.
