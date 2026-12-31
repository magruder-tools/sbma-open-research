# Reproducing the L5 fiber comparisons

[Results and limits](myelin.md) · [Decision note](independent-plan.md) · [Source manifest](sources.tsv) · [Iida et al.](https://doi.org/10.1172/jci.insight.182123)

## Data checks

[myelin.py](myelin.py) reads S.Fig.8B,C for ventral root and S.Fig.8E,F for the central site in the supporting workbook ending s032.xlsx. Keep every row with a g-ratio, requiring a positive inner area, ratio strictly between zero and one, a sample label carried forward from the preceding rows and a fiber number. Within each arm, no two measurements have identical paired area and g-ratio. The figure's first plotted class contains all measurements up to 0.50. Subsequent classes have width 0.05. This grouping reproduces all four [histograms](results/fiber_histograms.csv).

For primary comparisons split on each distinct label. A control ventral-root label changes while the numbering continues at 101. One central control series restarts at 1 without a label change after 85 observations. Two names in each central arm share a prefix before the hyphen. [Group summaries](results/fiber_groups.csv) cover the printed names, prefixes, numbering resets and combined data. The name, prefix and reset choices each give a possible summary of the nine or fewer underlying sample combinations where three or fewer labels are present per arm. The reset sensitivity can instead produce four central control blocks, one with only six measurements. These alternatives diagnose bookkeeping sensitivity. None is asserted to be the animal map.

## Pairing by inner area

For each pair of sample blocks use a rectangular linear assignment, with absolute natural log area ratios as costs. Pairs beyond the selected cap have a cost greater than the largest possible sum from all permitted matches. Filter them out after assignment. This maximizes the number of compatible pairs and then minimizes their total log distance. Use caps of 1.05, 1.10 and 1.25. Treat the middle choice as illustrative. A cap of 1.10 on area corresponds to a diameter ratio of at most 1.049 for circles.

Summarize the AR-97Q mean minus control mean for the matched sets within each sample comparison, and average across comparisons with equal weight. Controls and disease-model samples can be reused across comparisons. The omission analysis drops a complete row and column of the sample-comparison table at a time. Empty and one-block cases have no meaningful omission check. See [all pairings](results/fiber_matched.csv) and [summaries](results/fiber_summary.csv).

[myelin_stress.py](myelin_stress.py) repeats the assignment at maximum cardinality with cost equal to the g-ratio difference and then its negative. A forbidden pair costs more than twice the total number of potential pairs. Each eligible cost has magnitude below one. Thus one additional feasible pair takes priority over every possible change in the sum of differences. Average the minima across sample pairs for the lower bound and the maxima for the upper. Reuse across sample comparisons makes both bounds attainable. This also covers ties in the original area-only matching. The calibration check changes the disease-arm areas by one common factor before matching. The g-ratios stay fixed. See [extrema](results/fiber_bounds.csv) and [sensitivity](results/fiber_stress.csv).

## Area profile and geometry

Quintiles use the full area distribution pooled within site. For each band take mean g-ratios by printed label, weight each label equally and subtract arm means. All labels contribute to each band, but the smallest label-band contains only three fibers. [Bands](results/fiber_sizes.csv) · [Equal-label means](results/fiber_standardized.csv)

[geometry.py](geometry.py) checks the effect of the ratio scale using the 1.10 matches. Approximate axon radius by √(area/π). A sheath surrounding a circle with radius r and g-ratio g would have thickness r(1/g − 1). Assign both fibers the geometric mean of their two radii to isolate the g-ratio contribution. Divide radii by the radius corresponding to the median area of that site. Physiological units are unavailable. Calculate a ratio of mean thickness proxies and a difference in those means for each sample comparison, then average over comparisons. For the band analysis, classify the pair by its common radius expressed as area. Band zero denotes the full set. These geometry transformations use the same observations and supply no independent confirmation. The script also checks maximum-cardinality bounds against exhaustive enumeration of small synthetic examples, including ties and unequal block sizes. [Geometry](results/fiber_geometry.csv)

## Commands

From this directory with the [listed packages](requirements.txt), supply the original workbook in INPUT. Use an output directory separate from INPUT. No source images or cell counts are required.

```sh
python3 myelin.py INPUT OUT
python3 myelin_stress.py INPUT OUT
python3 geometry.py INPUT OUT
```

The anatomical context is based on the cited reports and their abstracts. [Mouse transition-zone morphology](https://pubmed.ncbi.nlm.nih.gov/6613534/) illustrates why root position matters. [The boundary between peripheral and central glia](https://doi.org/10.1523/JNEUROSCI.0017-10.2010) can change in other mouse models. There is no evidence here of a boundary shift in SBMA.
