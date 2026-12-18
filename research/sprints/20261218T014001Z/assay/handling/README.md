# An external experiment predicts which SBMA contrasts disagree

AI-assisted, preliminary · 18 December 2026 UTC · [Initial clue, R13e](../diagnostics/) · [What the detection flags imply](../context/)

**Before choosing a replication panel, ask how blood was collected, processed and allocated to plates for cases and controls at each site.** Of 100 targets with the strongest positive responses to induced hemolysis in an independent experiment, 91 have a higher mean in NIH SBMA cases and a lower one in UCL cases relative to their respective controls. Those two directions coincide for 35 of 100 targets with the weakest absolute responses. Neither the extent nor the cause of any actual specimen imbalance is known.

![Case-minus-control log2 estimates at the two sites for 100 targets with large induced effects and 100 with small absolute effects](contrasts.svg)

## R14a | A forecast after seeing the overall association

At 11:20 we had seen the overall association and three high-response names. We expected at least 75 negative UCL estimates and a majority of positive NIH estimates among the top 100. We also specified the comparison sets and smaller and larger cutoffs. At 11:21–27 we found the following.

| Independent ranking by hemolysis coefficient H | NIH positive | UCL negative | Both | NIH > UCL | Median NIH | Median UCL | Median paired difference |
|---|---:|---:|---:|---:|---:|---:|---:|
| All 1,458 matches | 1,073 | 882 | 679 | 1,080 | +.175 | −.072 | +.261 |
| 100 largest | 97 | 93 | 91 | 99 | +.459 | −.709 | +1.110 |
| 100 closest to zero | 68 | 49 | 35 | 65 | +.094 | +.002 | +.104 |
| 100 most negative | 62 | 56 | 33 | 67 | +.087 | −.126 | +.143 |

The two means in each contrast are compared on the log₂ NPX scale. “NIH > UCL” compares **case–control differences**, never raw measurements across sites. Among the largest 25 H, 25/25 differences are larger at NIH. Among the largest 200, 196/200. Among 100 reselected after removing all 46 joint hits, 99/100. Direct worksheet XML and exact names, sacrificing three matches, recover all five counts and the medians for the top 100. Seventy of that hundred carry a red-cell annotation. Many assays share both donors and biology. A binomial test on a hundred nominally separate proteins would give false precision.

**R14c · 11:27–31.** Spearman correlation between H and the paired difference is .516 overall, .404–.584 within panels, .648 among annotated red-cell targets, .413 elsewhere and .439 after removing the highest 100. It reaches .724 among 348 targets reported above detection throughout both cohorts. Residualizing ranks against panel, dilution, the experimental freeze–thaw coefficient, UK Biobank associations with age, male sex and BMI, UKB detection and duplicate CV leaves .352 on 1,429 complete targets. These are covariates of assays. Patient-level confounding remains. Selecting fully detectable assays may itself select a type of biology.

## R14b | A check on scope, 11:21

All 100 high-response names matched the two ALS contrasts in [Chia et al.](../../als_effects/). There were 55 and 61 increases, median +.021 and +.017. Across all 1,438 common names, rank correlations with H were .064 and .033. This agrees with the prediction of attenuation. The two ALS groups are splits within one study and differ from the SBMA cohorts in processing, control mix, sample size and analysis.

**Only 13 of the 40 concordant SBMA targets are covered.** Of these, only CA3 ranks among the top 100. It has a large experimental H (+3.416) but large increases at both sites (+2.682 and +2.599). THOP1 has H +2.416 with increases of +.565 and +.442. H for EDA2R, ART3, RGMA, MSTN and HSPB6 is below .09 in absolute value. A common handling explanation for all the concordant effects is hard to sustain.

The [sensitivity table](same_panel.csv) subtracts 0.1H or 0.2H from the NIH estimate and adds the same amount to UCL, purely as arithmetic. Even the larger shift leaves CA3 strongly positive at both sites, but reduces NIH THOP1 to +.081. These fractions refer to coefficients on a log scale. They are neither fractions of cells lysed nor estimated corrections. Nonlinear mixing, different matrices and different starting concentrations could change them substantially.

## R14d | Direction of joint hits, forecast 11:21, result 11:22

The full SBMA results had been used in earlier analyses. Before examining these six jointly, we expected a majority in the NIH-positive, UCL-negative direction. **All six** passing both sites’ adjusted P < .05 and >50% detection with discordant signs follow it. HGS and NUDT5 rank 33 and 104 by H and carry red-cell annotations. HHEX, OTUD7B, SSNA1 and UFD1 are on the newer panels without coverage in this experiment. Dropping detection adds CDC37 (rank 307, red-cell annotation) and NARS1 (uncovered), both in the same direction. A same-direction filter can remove strong shared technical effects of opposite sign and change which biological pathways look enriched.

## What this can change

**R14a/c 7/10 for replication planning. R14b/d 6/10 for triaging named assays.** High confidence in these comparisons, low in attribution. Potential 8/10 if blinded processing records or indices explain the site difference and alter a replication decision. This is a follow-up to a correlation found in a wider screen. The experiment defines the ranking independently, but the SBMA outcomes are reused. Dozens of related cutoffs, strata and contrasts appear in the exports. The global baseline of 1,080/1,458 already favors NIH. Do not treat 50% as its null.

A real disease-related change in a blood cell compartment, different severity or activity, platelet contamination, processing delay, serum versus plasma, plate normalization or one influential draw can all produce correlated profiles. Uniformly changing a collection protocol across an entire site would require interaction, confounding or nonlinearity to explain a change in the within-site contrast. Ask for **case–control differences within each site** in objective hemolysis indices, draw-to-spin time, tube and matrix, platelet counts, plate allocation and storage history. Then check the site-by-case interaction on split aliquots with balanced assignment. First test independent blood-compartment rankings and the uncovered panels.

### Reproduce

Inspected primary materials include the [Tebbenkamp et al. workbook](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx), `Fig2 B.D+Fig3` A3:H5864, [Sun et al. tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx) ST3 and ST5, [Candia et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12053949/) Fig. 1 and Statistical Methods and [Supporting Data 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12053949.1/pr5c00069_si_011.xlsx) D and H for direct names and H. The experimental observations are 90 Olink measurements across six conditions in 15 donors. The analysis uses the published mixed-model coefficients. Use the two [Chia et al. summary files](https://doi.org/10.5281/zenodo.18894683) ALS vs Healthy-and-Neuro-Controls, fields Assay and logFC, with the [P18 exclusions](../../als_effects/). NIH contributed 15 cases and 15 controls, UCL reported 19 cases and 12 controls with repeats. See [count caveats](../).

Keep [context](../context/) and [diagnostics](../diagnostics/) alongside this folder. Use the same Python environment as R13. Run from this directory.

    python -B ranking.py data.xlsx sun.xlsx hem.xlsx discovery.txt replication.txt
    python -B check.py data.xlsx hem.xlsx
    python -B figure.py data.xlsx sun.xlsx hem.xlsx discovery.txt replication.txt

[All cutoffs](ordering.csv) · [Correlations](correlations.csv) · [Partial correlations](partial.csv) · [Direct XML](check.csv) · [Opposite signs](discordant.csv) · [Same signs](same_panel.csv). In correlations.csv n counts rows in the group. Each correlation uses available pairs. The columns nih, ucl and hem_row give source row numbers. In ordering.csv np_un means NIH positive with UCL negative.
