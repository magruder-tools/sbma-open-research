# Reproducing the cell-source comparisons

[Interpretation](origins.md) · [Initial methods](methods.md) · [Second decision note](specificity-plan.md) · [Reference plan](controls-plan.md) · [Checksums and download links](sources.tsv)

## Cell annotation references

**Purified cell data.** From [GSE52564](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52564), take the first 12 deposited samples, two per class. Read the gene-level FPKM worksheet for each. Remove non-unique symbols. Use the arithmetic mean of the two columns per class. Compare neuronal FPKM with myelinating oligodendrocytes (MO) and examine newly formed cells (NFO), precursors, microglia and astrocytes. Oligodendrocyte lineage cells at different developmental stages cannot be treated interchangeably. Fam155a, for example, is appreciably higher in precursors than in the myelinating group. Asic2 lacks a direct symbol match in this older table.

**Independent nucleus data.** From [GSE103892](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103892) use the six “Control” samples f1, m1, M4, M5, F3 and F4. Intersect the 18,000-column file by barcode with the cell-cluster file. Pool the groups labeled neurons or named neuronal subtypes and use explicitly labeled Oligos, OPC, microglia and astrocytes for the other classes. From 4,500 control barcodes this leaves 1,746 neurons, 707 oligodendrocytes, 404 astrocytes, 55 precursors and 33 microglial nuclei. The GEO fields say Brain, whereas the title, abstract and article describe spinal cord. Interpret the dataset cautiously. Use the fraction with at least one count for marker ranking and count sums per million for comparing expression. These reference data can have their own shared-background problem.

**Tagged fraction.** In [GSE225308](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225308), take paired naïve samples S21, S22, S23. Link the first six columns by Ensembl mouse ID. The primary ratio is (IP CPM + 0.5) divided by (input CPM + 0.5) for each pair. Use the median log₂ ratio, retaining genes with sum of mean input and IP CPM at least two. This filter and the offset are exploratory. Compare all mapped genes too. Show raw-count ratios and alternate divisors based on the median across genes of log counts relative to their geometric means, for genes with positive counts across the six uninjured or all 24 columns. Rescale to a comparable depth before offsetting. The 24-column check borrows size-factor information from injured samples. All reported comparisons use uninjured pairs only. [Scaling table](results/scales.csv) and [effect of scaling](results/enrichment_scaling.csv). No differential expression model was applied to this reference.

## Assignment using independent marker genes

The pilot neuron panel included Elavl3. That gene is also enriched on oligodendrocyte ribosomes in the tagged reference. I kept the initial classification and developed a disjoint second classifier. Both references must favor the same class over every alternative among five classes, with at least 1 mean FPKM and 1% detected in that class. The cortical oligodendrocyte value is the larger of NFO and MO. Rank markers by the product of (i) positive log₂ specificity over the nearest alternative in each dataset, capped at four each with offsets 0.1 FPKM and 0.01 detection fraction, (ii) square root of nuclear detection fraction, and (iii) log₂ of one plus cortical FPKM. Exclude both sets of original marker genes and the 20 selected outcomes. Take 30 distinct genes per group. Require at least three detected and a unique maximum. The strong rule requires at least five detected and a margin of three. The intersection rule requires agreement with the original classification. [150 markers](results/new_markers.csv) and [class comparisons](results/new_gates.csv).

## Reference sets and projection

Remove all initial and new marker genes and all 20 targets before constructing the control sets below. Count each gene once. A gene may belong to several sensitivity sets.

| CSV label | Definition | Count |
|---|---|---:|
| neuron_control | Mean neuronal FPKM ≥5 and ≥10 times each of astrocytes, microglia, NFO and MO | 221 |
| myelin_control | Mean MO FPKM ≥5 and ≥10 times each of astrocytes, microglia and neurons | 78 |
| three_sources | Neuron control, plus tagged log₂ ratio below −2, input ≥2 CPM and nuclear neuronal CPM ≥1 and at least double oligodendrocyte CPM | 146 |
| longer | Neuron control with genomic span over 200 kb | 38 |
| distal_long | Same tagged and nuclear conditions as three_sources, cortical coverage and span over 500 kb, without the cortical enrichment criterion | 76 |
| myelin_spinal | Tagged log₂ ratio over 1, tagged CPM ≥2 and nuclear oligodendrocyte CPM over twice neuronal CPM | 694 |

In a library let O and I denote rates per 10,000 molecules in the oligodendrocyte and immune gates. For gene g, estimate O(g) by multiplying I(g) by the ratio of summed O to summed I over the reference set. Repeat separately in all eight libraries. For a target set, sum gene rates first and take the log₂ AR-97Q to wild-type ratio. A positive excess means that the measured ratio exceeds the projection. All target genes are excluded from the reference. Immune, astrocyte and neuron projections, changes on omitting each target, gene-specific results, absolute amounts and within-gate ratios are reported separately. A scalar cannot change within-library ranks. The rank association therefore reflects the raw ordering of the shared genes.

[heldout.py](heldout.py) repeats the projection for each gene in positive and negative control sets. If a control gene is also used for scaling, omit it when calculating its prediction. Require at least 20 molecules in the target cell group to score a gene in a library. Retain zeros in the source group. The normalized absolute error is the sum of absolute deviations divided by the sum of observed levels among scored genes. The twofold agreement rule is descriptive and post hoc. The groups are not independently sampled replicates. See [each library](results/heldout.csv), [summary](results/heldout_summary.csv), [reference amounts](results/transfer_libraries.csv), [individual gene contrasts](results/transfer_genes.csv) and [summed ratios](results/relative.csv).

## Matching checks

Use unique protein-coding genes mapped to the external tagged experiment with ≥50 combined molecules in the given pair of SBMA gates and the same minimum external abundance. In [challenge.py](challenge.py) remove all assignment markers and the 20, then also the six-week top and bottom 100. Match genes depleted at least twofold in the tagged reference to genes enriched at least twofold. Maximize pairs without replacement subject to differences ≤0.25 in log₂ span and log₂ mean of the two observed per-nucleus rates, then minimize total absolute log distance. Repeat at 0.125. Partial correlations residualize ranks on ranks of span, annotated exonic length, mean rate and external input CPM. See [pair summaries](results/matched_enrichment.csv).

A separate [nearest-neighbor check](results/nearest.csv) characterizes the six-week tails at all four ages. For each gene, take ten neighbors by Euclidean distance on log₂ mean rate, optionally adding log₂ span and the signed log₂ tagged ratio, excluding marker and tail genes from the neighbor pool. Neighbor sets can overlap. The selected genes are unusually long, abundant and depleted, and the nearest neighbors still differ considerably. The [individual rows](results/nearest_top20.csv) give median absolute mismatches. Selection on observed change favors large residuals at six weeks.

## Commands

Run the [initial steps](methods.md) first. Add the three GEO series matrices and their four supplementary inputs in [sources.tsv](sources.tsv) to the same input directory. Keep the same cache and output folders. Use xlrd 2.0.1 in addition to the original dependencies. Run in order.

```sh
python3 references.py INPUT CACHE OUT
python3 independent.py INPUT CACHE OUT
python3 transfer.py INPUT CACHE OUT
python3 challenge.py INPUT CACHE OUT
python3 heldout.py INPUT CACHE OUT
```

[references.py](references.py) reads source files directly. [independent.py](independent.py) makes the second assignment. [transfer.py](transfer.py) reports both [equally weighted nuclei](results/transfer_cell.csv) and [pooled molecules](results/transfer_pool.csv). Corresponding unmodified values are in [the cell summary](results/gate_checks_cell.csv) and [the pooled summary](results/gate_checks_pool.csv). All analyses are exploratory and retain the same limited set of SBMA libraries.
