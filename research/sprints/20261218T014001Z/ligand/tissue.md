# Muscle differentiation can reproduce a misleading signal

**P60g,h · AI-assisted preliminary work · 18 December 2026 UTC**  
[Previous result](transfer.md) · [Replay and limitations](tissue-methods.md)

In culture, differentiating mouse muscle cells can increase **Eda2r** by more than three log₂ units while moving away from the wider response to direct EDA-A2. For a researcher evaluating this pathway in SBMA, the first controls to add are cells at the same stage of differentiation, and muscle samples matched for fiber composition and denervation.

## P60h · A test that mostly worked and one that failed

**Predicted at 17:43, read at 17:49 UTC.** We expected differentiation to increase genes suppressed by EDA-A2, and the inflammatory ligand RANKL to favor induced genes. The first four columns below concern individual RNA changes. The final column compares 100 genes raised by EDA-A2 with 100 lowered by it, after accounting for abundance. Positive favors the acute ligand pattern. See [P60c](transfer.md) for the rationale and limits.

| Comparison | Eda2r | Nfkb2 | Map3k14 | Relb | Broad difference |
|---|---:|---:|---:|---:|---:|
| [C2C12 day 3 vs myoblast](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE84158) | +3.34 | +0.22 | +0.83 | +1.08 | −1.28 |
| Same series, day 7 vs myoblast | +3.78 | +0.11 | +0.37 | +1.21 | −1.35 |
| [C2C12 day 7 vs day 0 on plastic](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE148667) | +3.28 | −0.24 | +0.05 | +0.71 | −1.14 |
| Same series, primary cells day 7 vs day 0 | +1.75 | +0.08 | −0.92 | +0.24 | −1.75 |
| Same series, C2C12 patterned gel vs plastic at day 7 | −0.20 | +0.39 | +0.11 | +0.40 | +0.06 |
| [RANKL vs vehicle at 48 h](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149606) | +0.15 | +0.37 | −0.05 | +0.62 | +0.26 |

The **genes suppressed by EDA-A2** rose by +1.52 relative to matched genes during differentiation to day 3 in the first study. The induced genes also rose, by +0.24. Day 7 repeats the imbalance, with a change in culture conditions. The second study has three libraries per condition and a related result on all three substrates.

A stronger claim about **later maturation fails**. The [gel study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6555731/) reports more mature properties on patterned gelatin. At a fixed day the comparison with plastic gives +0.13 and +0.06 at days 4 and 7. Comparing day 7 to day 4 on a fixed substrate gives only −0.07 to −0.13 across C2C12 arms. Large differences across the transition from myoblasts to myotubes cannot be assumed to measure subsequent maturity or to explain every difference in an adult muscle. RANKL moved the score as expected and increased Cxcl10 by +1.49, but produced little Mymx response (+0.04).

### When better evoked movement coexists with higher RNA

[Vajtay et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6485730/), Fig 3 and Discussion, found that directly stimulating mouse whisker-pad muscles after facial motor nerve transection evoked larger, faster and more sustained movements starting at day 2. The nerve was cut. This was a direct stimulation experiment and says little about voluntary control.

In their separate [RNA series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE121590), we predicted a higher four-RNA average despite this unusual physiological response. Three mice per time point contributed paired samples. The four-RNA average rose +0.30, +0.82 and +0.82 at days 1, 3 and 7. Eda2r alone rose +0.87, +1.92 and +2.52. The broad differences were +0.03, −0.05 and −0.32. At day 7 all three omit-one-pair estimates for the broad difference were between −0.34 and −0.31. The three-pair sign test has only eight allocations. Tissue includes skin. The movement experiment involved nine other mice. No individual RNA–movement correlation can be calculated.

**Impact 5/10.** Moderate confidence in the need for stage controls, high in the arithmetic and low in the transfer to human bulbar symptoms. Potential 7 if the same controls change the interpretation of matched human disease samples with direct pathway and physiological measurements.

## P60g · Which part is sensitive to muscle type?

**Predicted after seeing the gene names at 17:33, refined 17:43, tested 17:47–53 UTC.** Healthy slow-versus-fast comparisons resembled chronic denervation on the broad difference. The four-RNA average was much less consistent.

| Comparison, slow relative to fast | Four-RNA average | Broad difference |
|---|---:|---:|
| [Isolated type I vs IIb, untrained](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE244547), three libraries per group | +2.41 | −0.61 |
| Same study, trained | +0.74 | −1.04 |
| [Whole soleus vs extensor digitorum longus](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE287451), ages 3 / 24 months | −0.02 / −0.09 | −0.18 / −0.79 |
| [Ten fibers per group on arrays](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE23244) | Eda2r unavailable | −0.43 |
| [One pooled array per group](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154721) | −0.15 | −0.71 |
| [Whole soleus vs gastrocnemius](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198266), four age and exercise strata | −0.31 to +0.36 | −0.70 to −0.52 |

**Correction to the first interpretation.** The large +2.41 in isolated fibers looked as if ordinary muscle type could explain both findings. The untrained fast libraries detected 5,223–11,737 genes compared with 13,264–18,244 in the slow group. For each signaling gene we selected 100 other genes detected in the same number of libraries and similar in average log abundance. Subtracting their mean reduced +2.41 to **+0.21**. Omitting one library at a time with those matches fixed gives −0.29 to +0.72. With median-ratio normalization, +3.93 becomes +0.48. Both real cell differences and library complexity can affect detection. The raw four-gene comparison deserves little weight. In the independent ten-fiber array study all three mapped signaling RNAs were lower on the slow side.

**Does removing the muscle-type genes resolve the disease pattern?** In older AR113Q vs WT muscle the difference is −0.21 initially and −0.29 after excluding every available gene differing by at least one log₂ unit in either of the first two untrained references (isolated fibers and whole young soleus vs EDL). Antisense-treated vs WT gives −0.19 and −0.21. Even after discarding the 10% largest absolute changes separately within each arm of the original score, these differences are −0.25 and −0.22. The sign in month-one AR100Q vs WT instead **flips from +0.22 to −0.17** with reference-based filtering. Only 29 of 100 upper and 19 of 100 lower genes survive the latter exercise. The young result is sensitive and the filter is too severe to isolate a causal mechanism.

**Mixed external checks.** Two more day-14 denervation studies agree that the four RNAs increase. [GSE62812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE62812), gastrocnemius arrays, gives +1.26 with essentially **zero** broad difference under either of two annotations. [GSE303861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303861) gives +1.98 and −0.30 in WT tibialis anterior and +1.99 and −0.33 after Fgf21 deletion. Each condition in the latter series has just one pool. Treat these as directional observations.

**Impact 5/10.** Moderate confidence that a broad resemblance is vulnerable to fiber type. Low confidence that fiber type alone explains the chronic pattern. Potential 7 if this changes a target decision in independent diseased samples with matched cell types. An important control is a direct assay of receptor-dependent signaling in the same fibers, with a measure of force or repair.

[Methods, all comparison families and replay](tissue-methods.md)
