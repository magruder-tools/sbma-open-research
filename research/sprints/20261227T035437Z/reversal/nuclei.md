# Can mixtures of wild-type nuclei explain the calcium-handling RNA pattern?

**27 December 2026 · Exploratory analysis of [GSE305396](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396).** Three untreated mutant and three untreated wild-type male mice, 52-week tibialis anterior. This is a separate experiment from the [bulk ASO comparison](ratio.md). It tests a possible explanation for the disease contrast. No treated nuclei were studied.

## First test, 07:52 UTC · An unusual control

The [earlier work](../../20261218T014001Z/aldehyde/uchl1/cell-results.md) established a striking concentration of Sln and Chrng in one control. We predicted that the two transcripts would be detected together in that mouse beyond a simple explanation by sequencing depth and myosin composition.

In WT2, of 5,620 nuclei meeting a structural muscle filter, 163 had Sln, 95 had Chrng and **12 had both**. Conditional on each marker's detection count within depth and myosin strata, 3.33 are expected under independent placement. The upper tail under this artificial exchangeability model is .000076. Finer strata give 3.56 expected. Excluding nuclei with Col22a1 or Chrne gives 11 observed and 3.22 expected. The pattern agrees with the prediction for this specimen. Nearby nuclei can share a fiber and RNA contamination could affect several nuclei. The tail probability cannot establish biological replication, a disease effect or a mechanism.

| Mouse | Muscle nuclei | Sln UMIs | Chrng UMIs | Atp2a1 UMIs | Atp2a2 UMIs |
|---|---:|---:|---:|---:|---:|
| WT1 | 6,835 | 8 | 5 | 158,446 | 386 |
| WT2 | 5,620 | 243 | 173 | 139,748 | 494 |
| WT3 | 3,277 | 8 | 8 | 89,037 | 234 |
| AR113Q1 | 1,600 | 144 | 3 | 21,496 | 199 |
| AR113Q2 | 2,543 | 316 | 6 | 34,537 | 401 |
| AR113Q3 | 3,023 | 967 | 6 | 36,323 | 420 |

UMIs are molecular counts from the single-nucleus assay. An RNA with multiple counts in a nucleus contributes once to detection. In the three mutants, only 3, 6 and 6 nuclei, respectively, have detectable Chrng. This makes a co-detection test in each mutant imprecise.

## Second test, 08:36 UTC · How flexible must a mixture be?

For each wild-type mouse divide muscle nuclei by the uniquely highest of Myh4, Myh1, Myh2 or Myh7 counts, or a tie including no reads. This is a coarse description of nuclear RNA. It does not assign intact muscle fibers. Estimate sums for each mouse and group separately. Ask how much Sln the most favorable combination of these reference groups can produce, while matching a mutant's **two pump totals** exactly. Each reference group has its own arbitrary nonnegative weight. The same weight applies to every one of its transcripts. Even implausible mixtures are allowed. We also minimize Sln to check feasibility on both sides.

| Reference subdivision | Mouse 1 | Mouse 2 | Mouse 3 |
|---|---:|---:|---:|
| Myosin group only, 13 occupied groups | 3.52 | 4.78 | 13.92 |
| Also separate Chrng detected, 21 groups | 0.42 | 0.46 | 1.33 |
| Also separate Ankrd1 detected instead, 24 groups | 0.73 | 1.002 | 2.92 |
| Instead separate junction markers, 24 groups | 2.48 | 3.40 | 9.89 |
| Instead separate by capture depth, 122 groups | 0.08 | 0.11 | 0.32 |
| Separate by four marker sets, 86 groups | 0.12 | 0.13 | 0.38 |

Entries are observed Sln divided by the maximum achievable with those fixed reference profiles. Greater than one excludes the observed value under that particular model. **The coarsest cell composition explanation fails. The unrestricted claim that no mixture could explain these counts also fails.** Separating cells by capture depth alone makes all three triples reproducible on paper when unrestricted weights and tiny bins are allowed. Excluding groups with fewer than 20 nuclei leaves only one of three feasible for that rule. The lower endpoint can matter too. Some filters prevent matching the pumps themselves. Neither a feasible fit nor its failure establishes the real tissue composition.

**A deliberately extreme test.** Allow each individual wild-type nucleus its own weight, chosen using the three outcome counts. The minimum ratio of largest to smallest weight that matches the three outcomes up to common scale is 11.40, 16.49 and 72.55 for the respective mutants. With WT2 alone it is 4.42, 6.45 and 26.91. With WT2 removed it is 125, 184 and 1,087 after rounding. This calculation can exploit counting noise and zero observations. It shows how much the example depends on one reference mouse.

## Forecast before adding another constraint, 08:37 UTC

We have seen the Chrng totals and selected the WT2 comparison for that reason. This next test is a consistency check on an apparent explanation, not a blinded validation. In cases where separating the Chrng-positive subset rescues the three-measure fit, does the smallest possible predicted Chrng itself exceed the observed level? Expect this to happen for the first two mutants under the myosin-plus-Chrng rule. Also test the more flexible depth and combined rules that already fit all three targets. If the mismatch disappears on finer partitioning, record it. No claim of a new independent dataset is intended.

## Files and definitions

The [earlier reader](../../20261218T014001Z/aldehyde/uchl1/sn_input.py) verifies all three public files. Retain genes detected in at least two barcodes per mouse, 300–4,000 genes per nucleus and at most 10% mitochondrial UMIs. Require at least three of Ttn, Neb, Dmd, Ryr1, Obscn and Myom1 detected and at least ten combined UMIs. This analysis reproduces the prior filter with 26,786 retained nuclei before the muscle criterion. See the [prior discrepancy with published totals](../../20261218T014001Z/aldehyde/uchl1/methods.md). No claim to reproduce the exact article clusters.

- [nuclei.py](nuclei.py) convolves hypergeometric distributions conditional on margins. Depth strata use half-log₂ bins excluding the two target counts. The fine check adds bins of detected features and mitochondrial fractions. [Animal totals](results/nuclear_sums.csv) · [Co-detection checks](results/nuclear_pairs.csv). Additional combinations are exploratory, with no multiplicity adjustment.
- [mixtures.py](mixtures.py) solves linear programs, checks a dual certificate where finite and cross-checks individual weight ranges by an independent geometric calculation. Junction means either Col22a1 or Chrne. The combined rule uses Chrng, Ankrd1, junction and any of Myog, Scn5a or Runx1, in addition to myosin. Depth bins exclude the three fitted transcripts. [Mixture checks](results/mixtures.csv) · [Weight ranges](results/weight_span.csv).
- With the repository tree intact, run both scripts with the same argument, the directory containing the [GEO files](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305396/suppl/) and [sample metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305396&targ=gsm&form=text&view=quick) saved as snr.txt. Use Python 3.12 with NumPy, pandas, SciPy, openpyxl and threadpoolctl. Keep assertions enabled.

[Fourth measurement · The Chrng amount challenges the three-RNA fit](chrng.md)
