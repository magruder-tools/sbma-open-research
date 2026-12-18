# X11b · A closer reference for the unexpected mouse RNA

**18 December 2026 UTC · AI-assisted, preliminary.** Prediction 05:20, result and locator correction 05:22, computation rechecked by 05:30. [First reference panel](../comparator/cells.md) · [Strain prediction](forecast.md) · [Source paper, Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/#Fig2)

The four RNA libraries labeled wild-type quadriceps in [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) most closely resemble an MN1 cell culture from an unrelated TDP-43 study. **All eight pairwise correlations with those two MN1 references exceeded all 12 with NSC-34**, the previous leading comparison. The two AR100Q groups still resemble muscle most closely.

We looked for this line after the broad neural culture result because the original paper reports using MN1 in other experiments. Before examining these expression outcomes we predicted that this reference would outrank primary neurons, whole muscle and the other neural lines using the X01 exclusions, including after also removing the published recovery set. The [preceding public prediction](forecast.md) concerned mouse strain variants. The specific expression ranking prediction was recorded separately in the research log.

## Expression ranks

| Reference | Correlation with nominal wild type | Genes or samples involved |
|---|---:|---|
| MN1, GFP control | **0.9160** | 2 libraries |
| NSC-34 | 0.8937 | 3 related controls |
| N2A-A5 and Neuro2a | 0.8814, 0.8794 | 2 studies |
| Nearest whole muscle | 0.6387 | 52-week mouse WT |
| Primary cortical neurons in the MN1 series | 0.6219 | 2 wild-type controls |

* Across the **13,433** common autosomal genes passing the original marker and proliferation mask, take each library's fractional expression, average within group, rank genes with ties averaged and correlate the ranks. D and T, the groups labeled AR100Q saline and treated, both favor the two-month quadriceps reference at 0.9760 and 0.9276. Their correlations to MN1 are 0.6042 and 0.6458.
* Separately ranked W-to-MN1 libraries give 0.9073–0.9160 versus 0.8873–0.8959 for W-to-NSC-34. Pairs reuse libraries. Other MN1 conditions, set aside from reference ranking, give 0.8983–0.9194. The gene count drops to **12,942** after excluding the mapped recovery genes. The group correlation to MN1 rises to 0.9167. The larger length-adjusted reference set yields 0.9149 with MN1 and 0.9020 with another Neuro2a experiment. All six mask and scaling choices rank the MN1 controls first.
* [GSE111775](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111775), [Neelagandan et al.](https://pubmed.ncbi.nlm.nih.gov/30357366/). We inspected the GEO sample descriptions and featureCounts tables. Use total RNA, exclude ribosome footprint libraries. The two MN1 control dates are [GSM3039576](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3039576) and [GSM3039582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3039582). Although the overall design describes three primary neuron replicates, only two unmodified primary neuron total-RNA controls appear in the series. They are [GSM3039592](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3039592) and [GSM3039598](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3039598). The initial log named GSM3039594 and GSM3039600 for these in prose. Those belong to an hTDP-43 WT arm. The two correct accessions were used throughout.

**Decision and limits.** This adds support for verifying all three specimen groups before using the 674-gene list. **Current impact 6/10**, shared decision with M05 and X01. High confidence in the observed ordering within this panel, moderate in the biological resemblance, low in specific source identity. Differences in culture, ancestry, library selection, annotation and platform can affect these rankings. The closest of a finite number of references cannot establish origin. Only a verified source map and matched tissue controls could turn this into a stronger attribution. It makes no claim about a clinical effect.

## Reproduce

Use Python 3.12, pandas, NumPy and openpyxl. Run in this directory with its sibling comparator directory present. Keep both input caches and the new output directory outside this folder. Previously cached X01 data may be reused. The code downloads and checks the [eight additional expression files](results/mnsources.tsv), reuses the [X01 methods](../comparator/cells.py) and verifies both output tables. A second parse matched both.

```sh
python3 -B src/expression.py /path/to/mn-cache /path/to/x01-cache /path/to/new-results
```

[Group ranks](results/mn_expression.csv) · [Library correlations](results/mn_individual.csv) · [Reference profiles and comparison sources](../comparator/cells.md#what-went-into-the-comparison)
