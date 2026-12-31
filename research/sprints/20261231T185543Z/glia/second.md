# The prediction of higher human MID1 failed in a second laboratory

**Priority change.** Downgrade a general increase in MID1 RNA in human SBMA motor neuron cultures. In the [first series](human.md), the SBMA cultures averaged about twice the control RNA level across conditions. I [recorded a specific prediction](external-plan.md) that both fractions of a second series would also be higher and stay higher after any one donor omission. **The estimates were 0.86 and 0.97.** Both are below one. This matters for prioritizing a cross-laboratory marker. It leaves open whether MID1 protein can modify pathogenic androgen receptor in a particular cell context.

[Onodera et al.](https://doi.org/10.1186/s13041-020-0561-1) have a different cohort and a different way of generating motor neuron cultures. In [GSE142612](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142612) there are 16 libraries, four SBMA lines and four control lines, each in two preparations. The paper places the two YF controls in one donor. We average their expression values before averaging donor groups. We also check the effect of dropping a deposited control labeled EKA, whose name does not match the paper's EKN3. No identity is assigned from the mismatch.

## How far can analysis choices move this result?

Ratios compare SBMA with controls. NT and P4 are labels from the accession. The [prior fraction check](../../20261229T205741Z/neurons/README.md) showed why a simple motor-neuron purification interpretation is uncertain. Both fractions come from the same lines. The results in the first two rows are primary.

| Comparison | NT | P4 |
|---|---:|---:|
| Four case versus three control donor groups, arithmetic | **0.858** | **0.970** |
| Omit any one case or control group | 0.773–0.974 | 0.783–1.149 |
| Omit one from each group | 0.718–1.021 | 0.719–1.278 |
| Count all four control lines equally | 0.809 | 0.923 |
| Keep either YF clone alongside the other controls | 0.789–0.940 | 0.948–0.993 |
| Without EKA | 0.773 | 0.958 |
| After median centering | 0.865 | 0.982 |
| After five reference genes | 0.921 | 0.987 |

**Signal availability is adequate to ask the question.** MID1 appears once, is positive in all 16 columns, has a minimum submitted value of 3,979 and maps by name to just ENSG00000101871 in Ensembl release 96. Compare ratios within each experiment. These units differ from TPM. Even the most favorable primary leave-one-out comparison remains well below a twofold increase. Small cohorts, line and donor effects, different sample preparations and different estimators mean this is not a formal demonstration of equivalence or a test of whether the two true effects differ.

**Why the disagreement might be informative.** In NT and P4 the six motor and cholinergic markers move higher in SBMA (1.67 and 1.72 on a log scale with offset 1), while a three-gene progenitor panel moves lower (0.65 and 0.56). The first series shows smaller shifts in those markers, particularly with DHT. A state-dependent effect is one possibility. Dividing by a marker cannot establish it. Looking across the same surveys, KCNIP4 and NRXN3 have higher group means on both sides of the comparison. They are long neuronal genes. Their specificity requires further testing.

[Primary ratios and sensitivity checks](results/second_mid1.csv) · [Gene coverage](results/second_coverage.csv) · [Marker and gene comparisons](results/second_panels.csv)

## Reproduction

Run [second.py](second.py) with `python3 second.py INPUT CACHE OUT` after [ipsc_load.py](ipsc_load.py), using the [source manifest](sources.tsv). The script reads the normalized RNA tables as deposited, checks line order and disease labels, verifies the common gene identifier, and checks the median-centered and reference-centered ratios on values with 1 added. Rows with at least 10 units in each of the 16 libraries and one nonnumeric symbol survive the matrix reference rule. Reference genes are RPLP0, TBP, PPIA, HPRT1 and GUSB. Center each log₂ reference value on its own mean across libraries and subtract the within-sample median deviation. For context panels, take the within-sample median of log₂ quantities with one added, average the paired control labels on this scale, and exponentiate the between-group difference. For individual-gene primary estimates, average the paired labels on the original scale. No raw count distribution is assumed. The two clone checks and label reallocations illustrate sensitivity.

**Interpretation across studies** · The [published MID1 evidence](https://doi.org/10.1038/s41419-022-05001-6) includes separate staining, mouse, tissue culture and biochemical experiments. The inconsistent human RNA result narrows which piece of evidence can be generalized. It does not resolve the proposed effect of MID1 on AR translation.
