# A small junction signal survives in a second SBMA model

**P65g and P65i · AI-assisted, preliminary · 18 December 2026, 21:41–21:43 UTC.** [First observation at 52 weeks, prior mouse null and methodology](sbma.md) · [Response to nerve injury](README.md)

**The relative Atp2a1 exon 22 skipping estimate is higher in AR100Q quadriceps at both ages.** Every mutant exceeds every age-matched WT at the primary setting. At earlier stages in the original AR113Q model the evidence is weak. This is an RNA measurement question. Neither the absolute number of skipped transcripts nor a pump defect follows.

## P65g · Different model and tissue

[GSE221480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480), [PRJNA914643](https://www.ebi.ac.uk/ena/browser/view/PRJNA914643). First two million paired records from each library. All start on the same sequencing run and lane. Use 16 exact bases per flank, both mates and orientations, count each pair once per junction. Average the two inclusion junction counts per library (I), then use 100 × skip / (skip + I). Give each library equal weight.

| Age and genotype | Libraries | Skip pairs | Two inclusion totals | Mean estimate | Range |
|---|---:|---:|---:|---:|---:|
| 1 month WT | 4 | 10 | 7,910 and 8,833 | 0.121% | 0.048–0.161% |
| 1 month AR100Q | 4 | 13 | 3,690 and 4,062 | 0.312% | 0.199–0.517% |
| 2 months WT | 4 | 5 | 7,993 and 9,305 | 0.057% | 0–0.098% |
| 2 months AR100Q | 3 | 6 | 1,654 and 1,795 | 0.336% | 0.206–0.479% |

The numerator barely changes while the denominator falls markedly. Differences are +0.190 and +0.279 percentage points. Exact absolute mean-difference tails are 2/70 and 1/35 under exchangeability. These are unadjusted checks in a much larger exploratory search. Across four flank widths, two quality thresholds and four denominator choices, differences stay positive even after dropping any one library. Perfect ordering does not hold for every specification. Removing repeated identical pair sequences gives +0.192 and +0.283 points. Using only the first million pairs weakens the result. At both ages a deletion can then change the sign.

**Independent method, same animals.** The forecast was higher relative skipping at 2 months and weaker separation at 1 month. In the [Salmon deposits](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221480/suppl/GSE221480_RAW.tar), compare the short model ENSMUST00000146973 with the long ENSMUST00000032974 in quant.sf. The short model spans only 681 bases versus 3,477 and should not be treated as a full alternative isoform. Its share of estimated fragments at two months averages 0.024% WT and 0.070% mutant. TPM shares are 0.159% and 0.464%. At one month this check **goes the other way** on the means, 0.161% vs 0.094% of fragments. One WT estimate reaches 0.532%. Assignment, effective length, coverage and sampling differ. The two-month direction is more credible than the one-month result.

## P65i · Earlier stages in the first model

[GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), tibialis anterior, first million pairs per library. WT versus AR113Q means at 5 weeks are 0.0958% vs 0.0950% (3 vs 4 libraries) and at 26 weeks 0.0949% vs 0.2209% (4 vs 4). All six mutant skip pairs at 26 weeks occur in one library. Absolute permutation tails are 35/35 and 70/70. A single omission can change direction at both ages. The extra sequencing prefixes for the same 52-week animals were incomplete at close and excluded.

**4/10 now, 6 with independent absolute measurements.** High confidence in what these prefixes count. Moderate confidence in a relative two-month signal, low confidence in generalized splicing or mechanism. Before using this as an endpoint, measure total Atp2a1, the skipped junction, both flanks and isoform protein by muscle and fiber type, with chronic denervation controls. Muscle, strain, timing and disease severity differ across models. The 2009 negative result discussed in [P65d](sbma.md) remains relevant.

## Replay

Follow [P65d dependencies](sbma.md). The two study-specific fetchers use exact 12-base flanks to retain pairs for all equal or longer flank checks. Archives are large. Keep read caches local. [Checksums](second.json) and [earlier series](earlier.json) are for compressed prefixes. The archive hash for the Salmon comparison is `91b67283b95878c952d87f3d5e076c49055f6f4249faa5d24b304a152ec744a5`. The modified scorer replicated all four original 52-week aggregate files byte for byte. An intermediate refactor reused the motif-width variable for read depth and failed that check. Those intermediate outputs were discarded.

```sh
set -e
python -B replicate.py cache cache/testpath second --fetch
python -B ages.py cache second result second
python -B timepoints.py cache earlier earlier --fetch
python -B ages.py cache earlier result earlier
curl -fL https://ftp.ncbi.nlm.nih.gov/geo/series/GSE221nnn/GSE221480/suppl/GSE221480_RAW.tar -o cache/testpath/GSE221480_RAW.tar
python -B modelshare.py cache/testpath result
```

For a **future**, separate within-library check, `python -B timepoints.py cache later later --fetch` then `python -B ages.py cache later result later` uses only pairs 1,000,001–3,000,000. This requires all 12 libraries. It cannot substitute for replication in different animals.
