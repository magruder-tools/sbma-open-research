# Reading the 40-marker table

[Open panel.csv](results/panel.csv) · [Study interpretation](README.md) · [Statistical methods](methods.md) · [Timing](activity.md)

Each row is one of the 40 proteins published with the same direction in both male discovery groups. A blank is an unavailable or inapplicable measurement. A zero is a value. Keep the header when sorting.

| Column or prefix | Interpretation |
|---|---|
| Protein | Published protein label. An assay targets a protein but may not distinguish all forms. |
| NIH, UCL | Published disease minus control difference on the log₂ NPX scale. Positive means higher in SBMA. |
| min_LOD | Smaller percentage above the limit of detection across the two sites. Neither percentage is arm-specific. |
| bound | Simultaneous Bonferroni lower bound for the smaller site shift along the better-supported direction. Units are log₂. A positive value supports a common direction. For direction, consult NIH and UCL. |
| m0_bonf, m0_holm, m0_bh | Adjusted P for the same direction beyond zero at both sites. The primary screen uses Holm below .05 after testing 5,846 directions and min_LOD above 50. |
| m50_holm, m100_holm | Same rule with margins 0.50 and 1.00 log₂ units. These do not denote percentages. |
| separate_UCL_stars | Printed category from Supplemental Fig. 1C in a distinct UCL group, 1–4 stars or a trend / nonsignificant result. Only 13 rows apply. |
| separate_UCL_figB_log2, separate_UCL_figB_p_hi | Approximate effect and conservative upper reading of the plotted P in Supplemental Fig. 1B. Axis uncertainty is included in the latter. |
| three_groups_figB_13 and related fields | Exploratory split-error rule using plot B or categories C for 13 or 40 possible tests. True indicates it passed that specific rule. These columns do not establish validation. |
| NIH_thigh, UCL_CK, UCL_6MWT, UCL_walk_item, UCL_stairs | Trait blocks for thigh fat fraction, creatine kinase, six-minute walk distance, walking item and stairs. r and P are copied from the study, which can give different directions for r and model t. p_Holm_40 adjusts the reported P within trait. |
| cycling_*h_SD, cycling_*h_pooled_q | Independent study in 25 healthy young men. Change since baseline in pre-exercise SD units and BH-adjusted P over 27,100 contrasts. Time is measured from exercise completion in hours. |

To check whether a large separation provides information beyond muscle injury, compare matched repeated changes in CK, function and protein from the same visits. This aggregate table cannot recover that analysis.
