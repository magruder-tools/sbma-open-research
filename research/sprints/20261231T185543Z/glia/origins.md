# Why the location of the RNA matters

**The strongest RNA increases attributed to oligodendrocytes in SBMA mice look unusually similar to a signal in immune cells from the same spinal cords.** A separate adult mouse reference links the increases to transcripts relatively scarce on mature oligodendrocyte ribosomes. This strengthens the case for checking where the RNA originates before inferring that these cells send a new signal to neurons.

This is an exploratory follow-up to [the initial reanalysis](README.md). The marker groups, thresholds and comparisons are diagnostics. No independent SBMA animals were added.

## 1. A separate spinal-cord measurement points in the opposite direction

In [Forston et al.](https://doi.org/10.1038/s41598-023-48425-6), a tag allowed RNA associated with mature oligodendrocyte ribosomes to be separated from the total spinal-cord preparation. I analyzed the three paired uninjured samples (each a pool of two 16-week-old female mice), taking the median of the three log₂ ratios after scaling to counts per million.

| Six-week SBMA oligodendrocyte RNA set | Measurable in the separate reference | Higher in the tagged fraction | Median log₂ tagged/input |
|---|---:|---:|---:|
| 20 largest increases | 19 | 0 | −4.57 |
| 100 largest increases | 92 | **0** | −3.89 |
| 100 largest decreases | 90 | **79** | +1.41 |
| Familiar oligodendrocyte markers | 14 | 14 | +2.24 |

Using median-ratio normalization instead gives 1 of 92 and 85 to 87 of 90. At nine weeks the corresponding main comparison is 1 of 94 and 73 of 86. These ages come from the same study. This pattern also extends beyond the eye-catching genes. Excluding the six-week extremes and marker panels, I compared 680 pairs of genes with similar genomic span and measured abundance. At six weeks the member relatively depleted from tagged ribosomes showed the larger SBMA increase in 459 pairs. At 13 weeks that count was 283 of 727.

**What depletion means.** The five candidates Asic2, Fam155a, Cntnap2, Grip1 and Nrxn3 were all relatively depleted in all three pairs. Four still exceeded one count per million in every tagged sample. Ribosome-associated RNA in healthy mature cells is an imperfect reference for nuclear RNA in younger diseased animals. Translation, age, sex, disease, the transgene and the sampled tissue differ. Low relative concentration cannot establish absence, failure of translation in SBMA or contamination.

**Other assays.** All 19 of the 20 genes matched in a [purified mouse cortex study](https://doi.org/10.1523/JNEUROSCI.1860-14.2014) were more abundant in neurons than myelinating oligodendrocytes. All 20 were also higher in neurons in an [independent adult mouse nuclear dataset](https://doi.org/10.1016/j.celrep.2018.02.003). These are separate method comparisons. None addresses the disease response directly.

## 2. Can other cells in the same tube predict the pattern?

I built a second set of cell assignments using 150 marker genes from those external datasets. It shares no genes with the first marker panels or the 20 highlighted genes. In these groups, 20 of 20 still rose at six weeks and fell at 13 weeks in both oligodendrocytes and immune cells. The immune gate has 135 and 282 nuclei at six weeks. At six weeks, 16 of 20 increased in astrocytes but their sum barely changed. The choice of summary matters.

Here is a stringent check on the *amount* of RNA. Use 221 other genes enriched in purified neurons to compare how much neuron-associated RNA appears in the two groups within each library. Multiply the immune group’s value for each target by that single ratio. **No oligodendrocyte value for a target enters its own prediction.** The cell types belong to the same preparation, and I chose to examine the immune group after seeing the broad pattern. This is a challenge to specificity. It cannot independently validate a biological mechanism.

| Mouse age | Observed fold change in the 20-gene sum | Projected from immune cells | Observed in the 221 other genes in oligodendrocytes |
|---|---:|---:|---:|
| 3 weeks | 1.21 | 1.21 | 1.21 |
| 6 weeks | **1.79** | **1.77** | 1.49 |
| 9 weeks | 1.35 | 1.30 | 1.34 |
| 13 weeks | 0.69 | 0.79 | 0.81 |

These are ratios of sums, with equal weight per nucleus. The earlier age table uses medians of the individual genes. With the 221-gene control, absolute amounts at six weeks were overestimated by about 21% in each group. That common error cancels in the ratio. Using three alternative reference sets, the six-week projection ranged from 1.59 to 1.97. The closest fold change should not be read as an estimate of the proportion explained.

Across the eight libraries, predicted and observed amounts were within a factor of two for all **160 of 160** gene–library combinations from the 20. Median within-library rank correlation was 0.992. It was 0.991 when both cell definitions had to agree. The same projection was within twofold for **24 of 593** eligible combinations from a separate myelin control set. These totals count repeated, correlated measurements. The myelin group was chosen for cell preference and differs in abundance. This is a diagnostic comparison without a hypothesis-test denominator.

## 3. Where the explanation falls short

- **Some targets depart.** At six weeks the projection based on 221 controls underestimates Ebf1 and Trpm3 changes by 0.76 and 0.60 log₂ units. The five planned candidates are within 0.24 log₂ units. The projection based on astrocytes is appreciably worse for the full 20, giving 1.26-fold at six weeks. The immune comparison is the strongest of several choices.
- **The long genes remain unusual.** The 19 covered genes in the top 20 retain a median excess of 0.42 log₂ units even against ten neighbors each chosen by abundance, span and tagged enrichment. Neighbors are imperfect and these genes were selected on their six-week change. A broad trend alone cannot account for every estimate.
- **The source is unresolved.** [Caglayan et al.](https://doi.org/10.1016/j.neuron.2022.09.010) found little overlap between Mog and Rbfox1, Snap25 or Syt1 in intact mouse cortex despite frequent detection by nuclear sequencing. Rbfox1 leads the SBMA six-week workbook. This motivates the concern about free RNA entering droplets. Glia can share a true response, immune cells can acquire neuronal material, and different nuclei can be captured together. The count matrices alone cannot distinguish these mechanisms.
- **Independent measurements still count.** The original team also reports PCR, immunoblots, microscopy, calcium imaging and coculture findings. [The assay-by-assay check](ancillary.md) finds that the imaging directions survive several challenges. This result challenges the specificity of one nuclear RNA argument. It does not establish that the underlying glial biology is wrong.

**Decision.** Give highest priority to localization in intact tissue and replication across individual animals. The first low-cost questions for the investigators are whether the unfiltered droplets and retained barcode lists are available, and whether cell-level images map to animals. Distinguishing an RNA shift inside an identified cell from RNA shared across the preparation matters more than adding another enrichment term to the same pooled dataset.

[Exact definitions and reproduction](reference-methods.md) · [Reference summary](results/references.csv) · [Individual markers](results/localization.csv) · [Alternate scaling](results/enrichment_scaling.csv) · [Matched pairs](results/matched_enrichment.csv) · [Transfer across gates](results/transfer_cell.csv) · [Control comparisons](results/heldout_summary.csv)
