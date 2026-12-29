# Which blood proteins would you measure again?

**29 December 2026 · AI-assisted secondary research · [40-marker comparison table](results/panel.csv) · [How to rerun](methods.md)**

**A practical split for an SBMA study.** Carry CA3 as a positive control for group separation, HSPB6 as a signal sensitive to collection timing and ART3 as a challenge for assays near their detection floor. Use CSRP3 to test the effect of recent exertion. Compare each with creatine kinase (CK) and function. None is established here as a diagnostic test, treatment target, predictor of progression or substitute for a clinical endpoint.

## A large case–control difference can tell little about walking

[Tebbenkamp et al.](https://insight.jci.org/articles/view/176383) reported 40 proteins with the same direction among 46 passing separate screens at NIH and UCL. We asked what difference the data support **at both sites** after allowing for every direction and every shared assay. There were 15 cases and 15 controls at NIH and 19 cases and 12 controls at UCL, all male. Some UCL participants contributed follow-up specimens. We used the published estimates and standard errors. The [model assumptions](methods.md) matter.

| Minimum change to clear in both groups | Across all 2,923 | Original detection rule at both sites | At least 80% detected at both |
|---|---:|---:|---:|
| Same direction, beyond zero | 24 | 23 | 13 |
| Beyond 0.25 log₂ units | 18 | 18 | 12 |
| Beyond 0.5 log₂ units | 13 | 13 | 7 |
| Beyond 1 log₂ unit, a twofold difference | 4 | 4 | 3 |

[Full results by rule](results/joint_counts.csv). The table uses Holm control of the familywise error rate at 5% for each margin. The simultaneous lower bounds in the next table use Bonferroni. The original detection rule requires more than 50% above the limit **in the combined samples at each site**. It can miss a problem in one arm. There is no clinical importance threshold associated with these cutoffs.

| Protein | NIH log₂ | UCL log₂ | Lower bound on the smaller increase | UCL 6-minute walk r | NIH thigh fat r |
|---|---:|---:|---:|---:|---:|
| CSRP3 | 4.43 | 4.90 | 1.50 | −.103 | .161 |
| MYBPC1 | 3.35 | 3.46 | 1.38 | −.057 | .150 |
| MYL3 | 2.83 | 2.68 | 1.19 | +.042 | .180 |
| TTN | 3.35 | 2.69 | 1.02 | −.036 | .029 |

All four have **r = .797 to .849 with UCL CK**. All are also flagged in Duchenne muscular dystrophy in the original Table 2. Three have nominal associations with the UCL walking item, which asks a different question from walking distance. For these four the smallest reported P for walking distance is .269. Across all 40 proteins, three walking-distance P values are below .05 and none clears Holm or Benjamini–Hochberg (BH) within the 40. The small samples cannot establish absence of an association. MYL3 even has opposite signs for the walk r and t. The [earlier audit of analysis subsets](../../20261218T014001Z/nesting/walk/) shows why a partial correlation adjusted for CK cannot safely be reconstructed by combining these rows.

A useful distinction for the next study is how strongly a signal separates cases from controls, how it varies with injury on the same day, and whether changes within one person predict later loss of function. For the last question collect repeated, time-matched pre-assessment samples, record recent activity and pre-analytical conditions, and test whether a model adds predictive value beyond baseline function and CK on participants who were held out throughout.

**Sensitivity.** All four clear the twofold bound under a worst-case single linear age adjustment at NIH, conditional on the simple model suggested by that workbook. MYBPC1 has only 70% above the detection limit at NIH. TTN drops below the twofold bound if UCL degrees of freedom are capped at 17. Requiring both checks leaves CSRP3 and MYL3. This illustrates fragility. The cap is a stress test. [Sensitivity table](results/sensitivity_counts.csv) · [Function and CK by protein](results/function_checks.csv)

## A separate case–control group gives a useful test

**None of the four above was on the smaller panel shown in Supplemental Fig. 1C.** The distinct UCL group has 12 cases and 12 controls. Only 13 of the 40 names appear. Ten show nominal differences. The Nido comparison uses new cases with discovery controls, so it is not an additional independent case–control group.

Our [prediction](holdout-plan.md) favored greater cross-site lower bounds. Across 30 pairs of a significant and a nonsignificant marker, this ranking placed the significant marker first 23 times. The larger of the two discovery P values, ranked smallest first, did slightly better at 24. Smaller absolute effect size scored 18. Of 286 possible placements of three nonpasses, 31 scored at least 23 for the lower-bound ranking. These proteins are correlated and selected. The small comparison does not establish a superior method. [All rankings](results/rank_check.csv)

| Marker | NIH, UCL log₂ change | Separate UCL, approximate log₂ | Why retain it |
|---|---:|---:|---|
| CA3 | +2.68, +2.60 | +2.16 | High detection at both discovery sites, large signal in all three, reported in other muscle diseases |
| ART3 | −1.51, −1.24 | −1.62 | Strong decrease, but at NIH just 16/30 are above the limit. A [previous ROC check](../../20261218T014001Z/assay/) suggests only 1–3 cases above it under a common cutoff. |
| HSPB6 | +1.45, +1.95 | +1.20 | 100% above the detection limit in both discovery groups. The [activity test](activity.md) shows a delayed rise in healthy adults. |

An exploratory two-stage check allowing for both discovery sites and the smaller panel flags CA3 and ART3 using only printed significance categories. HSPB6 also passes using the approximate volcano position. That last conclusion is conditional on plot calibration. See [figure details](methods.md) and [all 13 rows](results/independent.csv).

**RGMA and EDA2R** pass the less stringent BH joint-direction screen. Neither passes the familywise screen. RGMA has a prominent independent decrease but low NIH detection. EDA2R increases at all three sites and is readily detected in both discovery cohorts. Its relation to creatinine is [site-sensitive](../../../biomarker-cross-checks/). These are reasons for targeted follow-up, not reasons to discard the biology.

## Two more decisions

* [Choose the sampling time before interpreting a panel](activity.md). In a separate exercise study the immediate forecast failed. CSRP3 rose later. We also resolved 16,248 duplicated half-hour time labels using an independent coefficient identity.
* [Check a different plasma screen against both male cohorts](korea.md). Among 21 exact protein names from the Korean figure with measurements at both sites, eight have the reported direction at both. Afamin warrants a liver-focused sensitivity check.

[Joint evidence plan](replication-plan.md) · [40-marker table](results/panel.csv) · [Sources](sources.tsv) · [Methods and limitations](methods.md)
