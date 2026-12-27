# X1–X2 · The mouse data do not identify a particular cell line

**27 December 2026 · Public mouse RNA only.** [Background](../../20261218T014001Z/strain/) · [Prediction](forecast.md) · [Reverse prediction](reverse-plan.md) · [Methods](methods.md)

**The new result is unresolved.** It narrows what can be claimed in the [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) audit. The earlier expression and strain comparisons give reasons to check the RNA carrying the wild-type quadriceps labels, called W here. They gave relatively high similarity to one outside MN1 series. Other neural lines share part of that ancestry. The new test looks for more specific evidence after removing the informative A/J versus C57BL/6 reference differences. It finds too little credible overlap. Keep the request for a blinded check of the tissue and library records. Avoid assigning a source to W.

## X1 · Selecting on W

We looked for central bases repeatedly seen in W that differed from **both** reference transcript collections. Selection in two libraries, followed by checks in the other two, left **64 windows in 58 genes**. To compare the outside cell lines fairly, we then required the same sites to have at least three usable observations in each of MN1, Neuro2a and NSC-34. Only **three windows in two genes** qualified. The predeclared minimum was 20 genes.

| Minimum observations per group | Shared windows | Genes | MN1 minus Neuro2a | MN1 minus NSC-34 |
|---|---:|---:|---:|---:|
| 1, exploratory | 22 | 20 | +.135 | +.182 |
| 2, exploratory | 13 | 12 | +.032 | +.114 |
| 3, planned | 3 | 2 | +.056 | −.175 |

The numbers compare matching fractions for the W-selected base with equal weight per gene. Even at one observation, the first difference is below the predicted .15. The transversion-only subset there has only six genes against a floor of ten. Different depths change the available genes, so the rows do not estimate one common effect with increasing precision. [Site flow](results/flow.csv) · [Group results](results/comparisons.csv) · [Differences](results/gaps.csv)

**What was actually measured?** Two positions assigned to Lars2 each match three or more places in the mouse genome even with both flanks exact. All three cell lines carry the W base at high fractions at those positions. The Eef2 window has one exact placement plus three with one changed flanking position. Its MN1 fraction is based on two matches out of four observations. No planned position passes the stricter genomic uniqueness filter. Only six genes remain even at one observation after that filter. [Three windows](results/primary_sites.csv) · [Specificity challenges](results/specificity.csv)

The limiting coverage was in the two MN1 control prefixes. They contain 10.25 million complete records but cover only 22 of 64 windows. They have short reads and a different experimental design. Expression, depth, read length and chemistry can all matter. Pooling four additional MN1 conditions still leaves only two genes at the strict genomic filter and the original depth. Those four have a different intervention and belong to the same study.

## X2 · Start at the other end

We reversed selection after seeing the first result. Both MN1 controls had to show the same unusual base, independent of W. We found 15 initial candidates, then six windows in five genes after the offset and fraction checks. **None** survived the predeclared strict genome check. Under transcript-only filtering just two windows from one gene qualify at three observations in W and both other lines. All three group scores exceed .98. Other MN1 conditions, ordinary A/J and C57BL/6J quadriceps and the two disease groups each exceed .95 at the same sites. That pattern cannot distinguish the candidate reference. [Reverse flow](results/reverse_flow.csv) · [Matched subsets](results/reverse_summary.csv) · [Counts](results/reverse_sources.csv)

Both [primary](results/sources.csv) and reverse panels were counted twice, with rolling encodings and independent direct strings on all 31 source prefixes. The same candidates, reads and references enter both calculations. Agreement establishes computational consistency only. No result assigns a specimen, accuses an investigator or shows how the original data arose. Recovering the original sample map remains the useful test.
