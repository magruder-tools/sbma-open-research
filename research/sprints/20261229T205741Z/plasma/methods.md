# Blood analyses and reproducibility

**Exploratory, 29 December 2026.** Primary study sources are [Tebbenkamp 2024](https://insight.jci.org/articles/view/176383) Tables 1–2, Figs. 2–4, Supplemental Fig. 1 and the [supporting workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx). [Choi 2026](https://doi.org/10.1186/s40478-026-02377-w), [Koprulu 2025](https://doi.org/10.1038/s41467-025-59034-4), [Kurgan 2026](https://doi.org/10.1038/s42255-026-01621-w) and [Mi 2023](https://doi.org/10.1016/j.mcpro.2023.100601) supply separate comparisons. See the [file manifest](sources.tsv). Derived aggregate tables contain no patient identifiers.

## Common-direction tests

There are 2,925 NIH protein rows after excluding 14 lab rows, 2,923 UCL rows and 2,923 shared labels. For the two shared-study estimates b and standard errors s we recovered the effective t reference from each printed t and two-sided P. This is a model check. A fitted t-reference approximation may be imprecise for nonzero margins or small cohorts.

For each positive or negative direction d and margin m, take the **larger** of the two one-sided upper-tail P values evaluated at (d b − m) / s. Under the null that at least one site does not exceed m in that direction, the maximum exceeds or equals a valid null P, if that site's model is valid. At m = 0 with matching signs, twice the smaller directional maximum equals the larger two-sided P. We adjust across 5,846 directional tests, then apply detection filters. Holm is the primary familywise procedure per margin. Bonferroni and Benjamini–Yekutieli allow arbitrary dependence. BH is a less conservative sensitivity check requiring appropriate dependence. A common effect size or independence of proteins is not assumed by the Holm calculation. These protections cover the specified family under the model. They do not account for the larger exploratory search.

For each direction take the smaller site bound d b − t* s, where t* has one-sided tail .05 / 5,846. If the true minimum is below this bound, at least the site with the smaller true effect missed its bound. Applying the union bound to 5,846 directions gives a simultaneous lower bound on the minimum shift for each direction. Choose the larger of the two directional bounds. This construction covers a common minimum. It is not a simultaneous interval on both site coefficients themselves. Negative lower bounds cannot establish a common direction.

[All assay counts](results/joint_counts.csv) · [Target estimates](results/joint_inputs.csv) · [Summary for the original 40 and other BH passes](results/joint_screen.csv). The new low-detection pass at zero before filtering is ENPP2 at 50% in NIH.

## How conditioning changes agreement

Across all common rows, NIH case–control differences are positive for 74.9%, UCL for 40.0%. Sign agreement is 42.3% (45.0% expected if paired at random given those marginal signs). Pearson r is .218 and rank correlation −.069. After removing the 40, these become −.066 and −.112. Within the 46 selected at both sites the respective values are .876 and .924. The published .78 uses t statistics. This explains why strong agreement in a selected subset can coexist with poor transfer of most measurements. Neither calculation invalidates the other. The distribution of handling-sensitive proteins [differs at these two sites](../../20261218T014001Z/assay/handling/).

Starting with 185 NIH hits, 120 share the sign and 35 pass a one-sided Holm check at UCL with the same detection requirement. Starting with 280 UCL hits, 77 share the sign and 35 pass the reverse check. Screening at the first site and testing a fixed direction at the second addresses a different null from proving a common signal in both. [One-way counts](results/one_way.csv) · [All correlations](results/concordance.csv)

## Stress checks

In NIH, the source t and P imply 28 degrees of freedom, compatible with just a two-group model. The [previous numeric audit](../../20261218T014001Z/protein-age/) conflicts with a simple age-adjusted fit using all 30. If a common age slope is added to the simple fit, the signal-to-noise shift from ignoring age is bounded by q times the original SE. Here q ≤ .438 from Table 1 including rounding. With residual age–protein correlation r, original residual degrees of freedom D = 28, the standard error becomes s times the square root of (1 − r²)(D + q²)/(D − 1). Minimizing the adjusted lower bound over r is equivalent to subtracting s times the square root of q² + t*²(D + q²)/(D − 1) using the 27-df t critical value. This bounds sensitivity to adding one age slope only. It does not constrain arbitrary unmeasured confounding. Other checks cap the UCL effective degrees of freedom at 17 or subtract the median case–control estimate at each site while holding errors fixed. Median recentering is descriptive.

Fig. 4 contains 320 NIH and 800 UCL protein–trait rows. We used the supplied r and P, **without deriving P from r**. The UCL r and t signs differ in 65/800 cells, compatible with different covariate or visit rules. See the [prior model check](../../20261218T014001Z/partial/). We adjusted the printed tests within each trait and over all 1,120 cells. These are sensitivity summaries in a selected set using the same people. A change in a person's walking distance over time is not identified. [All trait counts](results/clinical_context.csv)

## Independent UCL comparison

We read [Supplemental Fig. 1B and C](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sd.pdf#page=1) manually and checked point colors in the embedded image. [Transcription](replication13.csv) uses a local origin 693 pixels from the image left edge. Panel B yields approximate log₂ effects and −log₁₀ P from the labeled points. Panel C supplies t-test significance categories. Its percent-of-control axis includes negative values and cannot be read as an ordinary percent of a positive protein concentration. We do not back-transform it.

We allow five pixels in either coordinate and vary axis slopes. This is a reading tolerance. Under the usual mutually exclusive star bins two single-star labels (EDA2R and MSTN) have smaller approximate P in B than their bins in C suggest. Both panels indicate nominal significance. A different comparison or plotting method could explain this. Clarify the test, unit and raw values before formal use. Markers without a B label are classified by panel C.

The post hoc three-group rule in [panel.csv](results/panel.csv) splits .05 equally between the full discovery family and a fresh set of 13 tests. Under fixed selection independent of replication outcomes, valid tests and matching signs, a false claim of transfer must involve a directional error in discovery or replication. Require discovery Bonferroni < .025 and independent two-sided P < .025/13 with the same sign. For printed stars use their most conservative thresholds. Repeating with .025/40 is a sensitivity check. Control of this hypothetical design does not validate post hoc choices, plotted approximations or unverified independence. [Ranking comparison](results/rank_check.csv)

## Public population mapping and manuscript cross-check

[ids.csv](ids.csv) preserves 38 exact HGNC symbols with unique UniProt accessions. The HGNC live file changes, so it is optional. All assays are retained in [sex_assays.csv](results/sex_assays.csv) after removing identical database joins. Population effects use Koprulu Supplementary Data 2, 4,979 aptamers and 2,923 antibody assays. Sign orientation was checked with KLK3 and pregnancy zone protein. For scale only, the tabulated hypothetical sex-only area for higher values assumes standard normal errors, no age or disease effect, beta in within-sex SDs and the original control mix. Rank-normalized coefficients need not satisfy these assumptions. Do not interpret it as an adjusted disease AUC.

## Replay

Run from this folder with Python 3.12 and NumPy, SciPy, pandas, openpyxl, Pillow and PyMuPDF. Supply a cache path outside the repository. The readers verify SHA-256 and retrieve missing inputs when needed. A new directory for derived outputs can be supplied as the second argument to all analysis scripts except panel.py, which takes that directory as its only argument. time_key.py takes an optional new file path instead and refuses to overwrite it.

```sh
python3 crosswalk.py /tmp/blood-sources
python3 population.py /tmp/blood-sources
python3 replicate.py /tmp/blood-sources
python3 stress.py /tmp/blood-sources
python3 independent.py /tmp/blood-sources
python3 exercise.py /tmp/blood-sources
python3 panel.py
python3 time_key.py /tmp/blood-sources /tmp/exercise-time-key.csv
```

Use [the original forecast](plan.md), [replication plan](replication-plan.md), [ranking plan](holdout-plan.md) and [activity plan](activity-plan.md) to distinguish knowledge at each stage. Several questions followed inspection of related results. No prospective registration, independent clinical validation or external peer review is claimed.
