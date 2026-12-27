# A denervation challenge passes, a disease-specificity claim fails

**27 December 2026, 10:54 UTC · Exploratory public-data reanalysis.** [Predictions before these comparisons](forecast.md) · [Full results](results/external.csv) · [Study-specific inputs](../../20261218T014001Z/muscle/M09bc-methods.md)

**The high Sln signal relative to both calcium pumps also occurs after nerve injury.** Adding one more comparison, Sln relative to Chrng, separates the particular late AR113Q samples from these surgical controls. Another polyglutamine disease model, R6/2, produces an even larger three-ratio pattern in the full data. This argues against treating that pattern as specific to SBMA or as evidence of persistent AR activity.

## What was compared?

For each gene, scale each library to a million units and average within group. The table shows the fold change of each ratio relative to that experiment's own controls. For example, the last column is the Sln fold change divided by the Chrng fold change. A value of 1 means that the two changed by the same factor. The three columns share a numerator. They are not independent confirmations.

| Mouse comparison | Sln / Atp2a1 | Sln / Atp2a2 | Sln / Chrng |
|---|---:|---:|---:|
| AR113Q vs WT, 5 weeks | 1.68 | 1.70 | 1.08 |
| AR113Q vs WT, 26 weeks | 44.39 | 11.28 | 34.35 |
| AR113Q vehicle vs WT, 52 weeks | 68.04 | 14.13 | 16.06 |
| AR113Q treated vs WT, 52 weeks | 23.50 | 13.97 | 16.77 |
| AR113Q treated vs mutant vehicle, 52 weeks | 0.35 | 0.99 | 1.04 |
| Denervation, day 14 gastrocnemius, SRP196460 | 136.87 | 96.02 | 0.77 |
| Denervation, day 90, same series | 837.69 | 132.08 | 2.15 |
| Denervation, day 14 gastrocnemius, GSE136627 | 27.43 | 16.07 | 0.12 |
| Denervation, day 21 tibialis anterior | 677.45 | 75.92 | 0.51 |
| Denervation, day 21 isolated EDL fibers | 211.79 | 23.23 | 0.41 |
| Acute injury, day 5, unrestricted diet | 124.26 | 2.31 | 0.88 |
| AR100Q quadriceps, two months, GEO group labels | 139.36 | 20.12 | 20.17 |
| SCA1 tibialis anterior | 170.97 | 28.61 | 1.70 |
| R6/2 quadriceps | 140.83 | 24.61 | 128.49 |

The 52-week counts and condition means provide a useful distinction. Sln falls after treatment, as does Chrng. Their relative change is about one. **The 16.77 is a residual versus wild type. It is not a 16.77-fold effect of treatment.** In [the within-mouse analysis](ratio.md) geometric summaries give slightly different numbers. The five-, 26- and 52-week libraries come from different samples. They do not describe individual trajectories.

## What could overturn this?

- **Dependence on a few mice.** Omitting one per group gives 10.20–29.44 for treated versus WT Sln/Chrng, 53.16–225.97 for R6/2 versus WT and 1.22–2.82 for denervation at day 90 when omitting a matched pair. The R6/2 Sln/Atp2a2 comparison ranges from 5.62 to 48.11, overlapping the 12.29–15.82 range for treated AR113Q. Thus the exact three-way ordering is fragile. The Sln/Chrng contrast remains striking in these data. Omission ranges describe sensitivity, not population uncertainty.
- **Sparse Chrng.** One of four 52-week WT libraries has zero. Mean Chrng on the analysis scale is 0.117 for WT and 0.180 for treated. The corresponding R6/2 control and disease values are 0.101 and 0.059. Adding 0.10 units to all four group means in each ratio shifts the 16.77 and 128.49 to 17.46 and 87.42. This arbitrary floor does not correct detection error. Use targeted measurement before using the denominator in another study.
- **Selection and normalization.** In a scan of 35 contrasts across 13 accessions, the two-month AR100Q and R6/2 comparisons meet or exceed the treated AR113Q point estimates in all three columns. Both do so again with median-ratio scaling. Many comparisons reuse animals or designs. The AR100Q archive and paper differ on the allocation of three versus four samples. See the [sample-map check](../../20261218T014001Z/muscle/M06-methods.md). Other SBMA cohorts do not consistently reproduce this pattern.
- **Differences in tissue, treatment and time.** R6/2 is a Huntington's disease mouse model. Its muscle, age and genetic background differ. It shares a laboratory with the late AR113Q work. The denervation data are surgical and may differ from intermittent denervation or reinnervation in SBMA. Finding separation here cannot rule out a denervation mechanism. A lower control signal in one study can enlarge every fold change.

## What to test next

Measure Sln and Chrng separately alongside both pumps, using the same muscle, age, collection procedure and assay in disease, nerve injury, and appropriate controls. Include reinnervation and a second disease model. Retain individual measurements near zero and report detection uncertainty. Link RNA to protein, fiber identity, nerve-terminal occupancy, calcium reuptake and function before deciding whether the residual is a cause, adaptation or marker.

## Source and replay details

- [GSE305395](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395), [GSE329198](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329198), [GSE221480](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221480). Use sample titles and column names. Biological comparisons are within studies. 
- [SRP196460 study](https://doi.org/10.1038/s41597-019-0185-4), [GSE136627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627), [GSE217928](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE217928) and [GSE313229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313229). The first two use recount3 base coverage. Sums of covered bases and expected read counts have different technical behavior. The comparison uses fold changes within each series.
- [cross.py](cross.py) lists input keys. [acquire.py](../../20261218T014001Z/muscle/acquire.py) uses [data](../../20261218T014001Z/muscle/data.csv), [additional contrasts](../../20261218T014001Z/muscle/contrast_inputs.csv) and [control sources](../../20261218T014001Z/muscle/severity_inputs.csv). The [reader](../../20261218T014001Z/muscle/state_inputs.py) uses uniquely mapped symbols and groups repeat regions by animal. Leave out both limbs together when suffixes identify pairs in the time series and acute injury study. Else omit every combination of one column per arm, including GSE136627 where pairing is unresolved. Use full-data scaling factors for omission sensitivities. MR uses geometric means of rows positive in all columns of each study subset. Alternative offsets of .01 and .10 are added on the per-million scale only.
- [Group means and detection](results/external_means.csv). For these data, positive means a value above zero in the processed matrix. It is not an assay detection threshold. For nominated comparisons with missing values, consult the number of finite omission results before interpreting ranges.

Run from this directory in the full repository with Python 3.12, pandas, NumPy, SciPy, openpyxl and xlrd. Keep assertions on.

```bash
python -c 'import cross, pathlib, acquire; p=pathlib.Path("inputs"); p.mkdir(exist_ok=True); acquire.check([v for v in acquire.manifest() if v["key"] in cross.INPUTS],p)'
python cross.py inputs
```

### Independent replay and a denominator discrepancy

A separate reviewer used the two original count matrices and GEO records without the earlier code or results. For the four comparisons involving 52-week AR113Q, treated AR113Q, SCA1 and R6/2, all twelve estimates agree to within **0.035%** after accounting for the library totals used. For example, in treated AR113Q the change in Sln relative to Chrng is 16.7754 when all count rows enter the denominator, versus 16.7698 using 55,258 of 55,492 rows with unique, present gene names. All four target genes have unique names. These sample-specific denominators can affect ratios of group averages. They cancel from the ratio within one sample.

The reviewer omitted one mouse total for the influence check. The main table instead omits one from **each** group together, giving wider possible ranges here. [Independent standard-library code](reconcile.py) reproduces the reviewer's point estimates at their reported precision, the main point estimates and the two-at-a-time extrema. [All 12 comparisons](results/reconcile.csv). Run `python3 reconcile.py inputs` after the commands above. The two calculations use the same animals.
