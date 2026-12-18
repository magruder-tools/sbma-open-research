# X01 · What public mouse profiles resemble the nominal controls?

**18 December 2026, 03:33:36 UTC. AI-assisted, exploratory.** [Forecast](forecast.md) · [Plan](plan.md) · [Initial archive check](../muscle/M05.md) · [Independent extraction](../archive-check/) · [Why this changes the recovery count](README.md)

**The four nominal wild-type quadriceps libraries resemble cultured mouse neural lines more than any of the whole-muscle references tested.** The eight other libraries from the experiment most closely resemble intact muscle. Each library gives the same broad answer as its labeled group. The gene selection, reference set and numerous technical differences limit any claim about origin. The appropriate next step is to verify the tissue, library and comparison key.

## Direct comparisons

In [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539), W denotes the reported wild type, D the AR100Q saline group and T the AR100Q treatment group. Compare Spearman correlations of expression ranks across 13,449 autosomal protein-coding genes after removing previously examined markers, ribosome genes and a curated list of cell-cycle genes.

| Reference group | Correlation with W |
|---|---:|
| NSC-34, three control conditions | **0.894** |
| N2A-A5, time zero | **0.881** |
| Neuro2a, vehicle | **0.879** |
| Closest C2C12 group, unstretched myoblasts | 0.755 |
| NIH/3T3 fibroblasts | 0.742 |
| Closest differentiated C2C12 group | 0.712 |
| Closest whole-muscle group | 0.639 |
| Brown adipose from aging atlas | 0.638 |
| Two-month quadriceps WT | 0.635 |
| Limb muscle from aging atlas | 0.621 |
| Brain from aging atlas | 0.612 |

D and T both match two-month WT quadriceps most closely, at 0.976 and 0.927. Unlike the cultured lines, adult brain is a poor match for W. The high correlation with the neural cultures does not establish motor-neuron identity. The included panel cannot represent all possible cell types, developmental stages, transformed cells, contaminants or protocols.

**Test on known reference groups.** Withhold every group from the same GEO series as the test group. Classify each remaining eligible test by its closest reference among all other series. Only four classes have support across multiple studies. This works for 9/12 groups, including all three neural and all five intact-muscle groups. The three errors confuse C2C12 myoblasts and myotubes. Taking mean similarity per class and using a separate marker score each get 10/12. The latter averages within-sample expression percentiles for 75 genes per class selected entirely from the other reference studies. Its four choices are whole muscle, neural culture, myoblast and myotube. This is an internal check across series, with few laboratory models. No accuracy outside these domains is implied.

**Sensitivity.** All three methods retain the W, D and T broad assignments when including the screened genes, excluding the 674 published recovery genes in addition to the marker mask, or adding length-normalized reference studies. On the expanded masked comparison, W favors a separate Neuro2a study at 0.902, followed by NSC-34 at 0.888. Adrenal medulla is 0.652. Nearest-group accuracy on this set falls to 9/14, with all five C2C12 groups misclassified between stages. Do not infer differentiation status. No independence is claimed for repeated use of the same cell line.

## What went into the comparison?

* **Neural cultures.** [GSE125654](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125654) GSM3579666–68, NSC-34 with transfection reagent alone or one of two negative controls. These are three related controls. [GSE268106](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE268106) vehicle 1–3, [GSE335602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335602) T0 samples 1–3. Sensitivity adds [GSE264224](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE264224) passage 1 controls. The [original study](https://doi.org/10.1038/s41467-023-36186-9) used MN1 cells in some experiments. No direct MN1 reference is used here. These are proxies.
* **Other cultures.** [GSE190029](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE190029) 1-hour no-stretch undifferentiated and differentiated C2C12, [GSE356281](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE356281) Veh1–5, [GSE316686](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE316686) b12 controls, [GSE351257](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE351257) NIH/3T3 controls. Sensitivity includes [GSE252533](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE252533) AR24Q based on C2C12 source fields and differentiation protocol despite an inconsistent series title.
* **Tissues.** [Primary quadriceps and other muscle references](README.md#sources-and-verification), 197 samples across 17 tissue profiles aged 3 and 6 months in [GSE132040](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132040), and for sensitivity [GSE72165](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72165) carotid body and adrenal medulla. Atlas tissues can share mice. The same atlas and whole-muscle studies contributed to earlier work.
* **Processing.** Use exact stable IDs or unambiguous gene symbols and Ensembl mouse 102 autosomal protein-coding genes on chromosomes 1–19. Remove duplicate mappings, require membership in all included tables, keep observed zeros and use average ranks for ties. Scale by the retained library sum, take the within-group mean then rank genes. The length comparison divides counts by the union of annotated exon lengths before scaling. Published FPKM and RPKM are already length-adjusted. Isoform and protocol differences make this approximate. The cell-cycle mask is incomplete. The strongest biological alternative is another proliferating or developmentally immature population absent from the panel.

**Current impact 7/10 for verifying sample identity before reuse, shared with M05b–c and M06.** High confidence in the measured ranking, moderate in broad resemblance and low in exact source attribution. **Potential 8/10** if a verified source map and independent matched experiment materially change target selection. Neither a relabeling nor a treatment effect is inferred. This tests one disputed RNA experiment. It does not adjudicate the paper's functional results.

## Rerun

Use Python 3.12 with NumPy, pandas and openpyxl. The script verifies the [shared](inputs.csv) and [cell comparison](cell_inputs.csv) manifests before analysis. Source headers and sample fields were examined. A clean reparse reproduced all five tables at 03:35 UTC.

```sh
python3 -B cells.py ../input-cache ../new-results
```

[Reference definitions](results/profiles.csv) · [All comparisons](results/resemblance.csv) · [Held-out studies](results/held_out.csv) · [Library checks](results/per_library.csv) · [Marker panels](results/panel.csv) · [Selection and mask](cells.py)
