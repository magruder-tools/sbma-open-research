# Urotensin in SBMA · a forecast that did not survive the measurements

**29 December 2026.** [Original forecast](../../20261227T035437Z/peptides/plan.md) · [Additional checks](plan.md) · [Methods](methods.md) · [Mouse comparison](mouse.md) · [Neonatal source-data note](p7.md)

**The late mouse spinal-cord signal is substantial. We could not establish a motor-neuron-specific human increase with the older culture data.** In particular, the case–control difference for UTS2 did not grow in the fraction labeled as enriched. This matters if selecting an assay to track or interpreting a case–control hit as an intrinsic property of diseased neurons.

The motivation comes from [Onodera et al., 2020](https://doi.org/10.1186/s13041-020-0561-1), the [2025 preprint abstract](https://doi.org/10.64898/2025.12.10.692869) and [Hirunagi et al., 2026](https://doi.org/10.1038/s41467-026-70244-2). The preprint reports disease-associated neuropeptides, including UTS2. The present analysis concerns **the earlier public data**. It does not reproduce or refute the later experiments. In particular, overlapping research groups or samples would limit independence. The 2026 paper also uses GSE142612 for a different analysis.

## N1 · The labels are well supported, the marker check fails

[GSE142612](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142612) has four case and four control induced pluripotent stem cell lines in two fractions. The accession describes NT as unpurified and P4 as purified. We paired the same line across fractions. Two control lines share a donor, leaving four case donors and at most three controls. The file label EKA differs from EKN3 in the paper. We kept it as a distinct control conditionally, then dropped it.

The original requirement was a positive median change in six motor and cholinergic markers in **at least six of eight lines**. It passed in **two**. The analogous five broader neuronal markers fell as a group in **all eight**. The paper's Fig. 4c compares the high-positive and negative fractions. NT is unsorted, so a direct comparison with those qPCR fold changes is inappropriate. Neither marker composite directly measures purity.

We checked a possible upload reversal using [the published supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC7029484.1/13041_2020_561_MOESM3_ESM.xlsx). Of 117 S1 results for which simple ratios were finite in both fractions, 115 are closer to NT. All 79 S2 results are closer to P4. Median absolute log₂ errors under the labeled mapping are 0.00085 and 0.00141. This supports the mapping to the **paper**, without authenticating the specimen identity. [Marker checks](results/human_controls.csv) · [Table comparison](results/table_alignment.csv)

## N2 · Rescue the question, keep the failed forecast

The group estimates use log₂(normalized quantity + 1) with the two clones averaged on this scale. The paired endpoint compares P4 minus NT in cases versus controls. Ratios below exponentiate these log differences. They are neither proportions of positive cells nor read counts.

| UTS2 comparison | Difference in log₂ units | Ratio | Absolute difference at least as large among 35 allocations |
|---|---:|---:|---:|
| Case / control in NT | +1.325 | 2.50× | 3 |
| Case / control in P4 | +0.463 | 1.38× | 22 |
| Change of the gap | −0.862 | 0.55× | 14 |

* UTS2 clears the expression floor in **every donor group in both fractions**. Each target maps to one released row and one symbol in the stated annotation. UTS2 is not a few-count detection here. UTS2B is related but distinct. The receptor UTS2R is much more sparsely measured and cannot establish whether a signaling pathway is active.
* The P4 estimate passes through zero if either one of the case donors or the uncertain control is omitted. It ranges from −0.109 to +0.951. Subtracting a median motor-marker score gives −0.320. Subtracting the broader neuronal score gives −0.141. A true signal can be removed by such adjustment. The result is sensitive to cell composition, subtype and maturation assumptions.
* The change of gap is **negative** in all seven donor omissions, whether either related clone is used alone, and across the planned added values. The direction of the initial enriched-gap forecast is wrong on these labels. With no marker requirement, the weaker positive P4 direction alone holds in the main analysis. The failed control prevents a claim about the biology of enrichment.
* Reallocating four case labels among seven donor groups yields only 35 possibilities. The donor groups were not randomly assigned. Counting eight lines gives 70 allocations by improperly separating the two related controls. These counts convey fragility.

[Primary results](results/human_summary.csv) · [Omissions](results/human_sensitivity.csv) · [Expression floors](results/human_floor.csv) · [Coded cell-line values](results/human_values.csv)

## N3 · A more discriminating observation

The two panels move differently. Comparing the motor panel **to** the neuronal panel within each fraction, then comparing fractions, yields an increase in eight of eight lines for medians of logged values and six of eight for means. Conversely, UTS2 falls relative to **either** panel in all eight lines under both full-panel calculations. In direct comparisons with the individual references, UTS2 falls in 38 of 40 comparisons with the five neuronal markers and 43 of 48 with the six motor markers. The same lines contribute repeatedly. Some individual reference choices differ. Three leave-one-marker-out motor medians permit a single reversal at the primary offset.

A reasonable interpretation is that selection changed *which* neurons or RNA molecules contributed. [Human spinal tissue](https://pubmed.ncbi.nlm.nih.gov/15379892/) shows urotensin immunoreactivity in only a **subset** of ventral horn motor neurons. [Mouse histology](https://pubmed.ncbi.nlm.nih.gov/16361078/) also points to a subset. The present data do not identify such a subtype. Alternatives include a differentiation or sorting effect and variable non-neuronal material. The observation is post hoc. [Follow-up plan](cross-plan.md) · [Normalizations](results/normalization.csv) · [Individual comparisons](results/ratio_support.csv) · [Alternative panels](results/ratio_choices.csv)

## N4 · Other peptides deserve a bounded look

CALCA and CALCB show larger unpurified contrasts, 4.53× and 3.77×. Each orders all 12 case–control donor pairs there. Neither has complete ordering in P4. Each yields 1/35 at least as extreme in NT considered alone. Comparing to the maximum absolute log difference across seven markers and three endpoints gives **13/35 and 20/35**. Standardizing each endpoint by its permutation spread changes these to 7/35 and 3/35. This is exploratory ranking. The ranking can change with scale. The two related genes are also not independent replications. Gene-level CALCA measurements do not identify the peptide product.

The next useful acquisition is a matched table of cell identity, maturation, bulk transcript and peptide measurements with distinct donor identifiers and explicit links between sample fractions. Existing material may suffice. The decision to revisit UTS2 as a human marker should depend on a donor-level association that persists within comparable cell populations and a measurement of the intended product. [Multiplicity check](results/human_multiplicity.csv) · [Context markers](results/human_context.csv)
