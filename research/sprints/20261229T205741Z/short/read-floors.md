# The same muscle data can reverse a junction comparison

**29 December 2026 · Post hoc check using the [matched GTEx table](results/matched.csv).** The data are from public reference tissues. No comparison of people with and without SBMA was made.

Imagine asking whether more samples show RNA entering androgen receptor exon 1b from exon 1 or leaving 1b for exon 2. A tempting explanation for an excess of outgoing signals is RNA starting locally in 1b. **Even the sign of this comparison can depend on a reporting rule.** An excess cannot identify where a molecule began.

## Hold the 474 samples and the earlier reported counts fixed

Count a sample once per junction if it passes that junction’s threshold. A sample can count on both sides. Subtract the incoming total from the outgoing total. This difference counts samples, with no inference about numbers of molecules.

| Compilation | Required reads in / out | Incoming | Outgoing | Out minus in |
|---|---:|---:|---:|---:|
| Earlier | 1 / 1 | 21 | 66 | +45 |
| Earlier, change outgoing cutoff only | 1 / 2 | 21 | 20 | **−1** |
| Earlier | 2 / 2 | 2 | 20 | +18 |
| Later, all reported positives | 1 / 1 | 25 | 16 | **−9** |
| Later | 2 / 2 | 2 | 16 | +14 |

The first reversal rests on one sample. The 46 outgoing singletons in the earlier data are enough to cause it. Applying the same two-read requirement to each side restores the ordering in both compilations and discards most incoming evidence. In the later data the 74,233-base outgoing junction already has no singletons. The shorter incoming junction can have them. The [length comparison](tissues.md) explains why. This is a sensitivity calculation on existing summaries. It does not recreate the later alignments or assign each changed observation to one cause.

**Does the definition of incoming matter?** Include the second acceptor three bases away and threshold the sum of the two incoming counts per sample. For the five rows above, totals entering the region are 36, 36, 6, 40 and 7. The outgoing-minus-incoming differences become **+30, −16, +14, −24, +9**. These are sums before thresholding, so one read at each acceptor passes two. The second acceptor need not correspond to the same transcript. Using unique run accessions in place of sample IDs gives the same muscle results for both definitions.

## Where else does the rule change the sign?

The table covers all five tissue groups in the matched analysis, using the single incoming acceptor, unique sample IDs and identical tissue labels. Columns give outgoing minus incoming sample counts. The middle column changes the earlier counts' reporting rule only.

| Tissue | Samples | Earlier 1 / 1 | Earlier 1 / 2 | Earlier 2 / 2 | Later 1 / 1 | Later 2 / 2 |
|---|---:|---:|---:|---:|---:|---:|
| Skeletal muscle | 474 | +45 | −1 | +18 | −9 | +14 |
| Left ventricle | 270 | +166 | +124 | +131 | +129 | +137 |
| Atrial appendage | 217 | +115 | +60 | +68 | +62 | +72 |
| Prostate | 118 | +3 | −8 | +6 | −10 | +3 |
| Cervical spinal cord | 76 | −1 | −2 | 0 | −2 | 0 |

The two cardiac groups retain a large excess. Prostate shows a sign reversal under the single-acceptor definition. With both acceptors included, its first two entries are −4 and −15, so that specific reversal disappears. Cord has too few positives to interpret. These comparisons are descriptive and were chosen after inspecting the data.

**Decision for reanalysis.** Report the two counts separately, identify both intron lengths and annotation settings, show how much evidence remains under a common rule, and seek independent [RNA-start evidence](caps.md) before interpreting a difference as a local start. Neither threshold establishes a protein. No prior SBMA study is assumed to have used this comparison.

**Reproduce offline.** Run [check_brief.py](../check_brief.py) from the sprint directory. The script uses the pos1 and pos2 columns for incoming, any_in and outgoing at one and two reads. [Coordinates and how to regenerate from Snaptron](methods.md) · [Receptor evidence](README.md)
