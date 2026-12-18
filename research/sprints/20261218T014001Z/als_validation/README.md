# A harder benchmark for an ALS protein panel

**P52a–e and P56c · 18 December 2026 UTC · AI-assisted, exploratory reanalysis.** The question for an SBMA study is how much a multianalyte comparison adds to neurofilament light (NEFL) measured under the same conditions. No SBMA samples entered these classifiers. The ALS groups are drawn from [Chia et al.](https://doi.org/10.1038/s41591-025-03890-6), Fig. 4, Extended Data Tables 1 and 5 and the [released assay measurements](https://doi.org/10.5281/zenodo.18894683). See [methods, replay and 11 tables](methods.md) and a [separate check of the posted feature search](software/).

**Decision.** Keep the panel for comparison. Give the NEFL reference the same clinical inputs. Use the same tube and assay workflow across diagnoses and sites, and freeze the threshold before testing. Ten of these 17 ALS proteins also appear in the [40 SBMA markers](../als_effects/). Few comparisons bear as directly on transport as those against actual neuromuscular mimics. We lack SBMA discrimination data for this panel.

## P52a/b · A strong measurement signal can coexist with a source marker

The paper includes tube in its models and explains why it matters. Its 492 Training and 122 Testing samples include 32 EDTA cases with ALS. All 32 had age recorded with a fractional part. So did 18/169 neurological controls and 0/57 healthy EDTA controls. All 356 heparin ages were whole years. All 169 neurological controls used EDTA. Most Italian sampling used heparin. NIH bridging was separate for the two tube types. [Source and control checks](../locus/tract/als/)

A deliberately crude check ranks tube and age-precision categories by case fraction in Training. Its Testing AUC is .793, falling to .616 for pairs of the same sex and tube. The age, sex and tube forest without this artificial flag reached .682. In the extra 46 samples the artificial check alone reached .913. The uneven recording is useful for identifying source structure. We see little evidence that the fitted protein models actually relied on age precision.

| Fixed reanalysis in Testing | All pairs | Same tube | Same tube and sex |
|---|---:|---:|---:|
| Tube and age precision check | .793 | .613 | .616 |
| Raw NEFL | .870 | .945 | .949 |
| Forest, ten shared proteins only | .841 | .869 | .869 |
| Forest, 17 proteins standardized within tube using training controls | .953 | .956 | .954 |
| Forest, 17 proteins plus age, sex and tube | .963 | .956 | .954 |
| Forest, NEFL plus age, sex and tube | .958 | .961 | .963 |

The ten are ACTN2, ART3, CA3, CSRP3, DUSP29, EDA2R, HSPB6, MEGF10, MYOM3 and NEB. Good separation persists when comparing people within the same sex and tube. These are estimates for new fits using the published list. None independently validates the choice of that list. The original authors tested removal of NEFL. The reverse question here is how much adding 16 other proteins buys.

[P52f–h](collection/) show how well the proteins themselves identify the collection system on held-out plates. [P53](operating/) reconstructs operating counts, including the separate UKB comparison group. [P54](timing/) checks the timing model.

## P52c · Where does the apparent gain over raw NEFL arise?

![Difference in AUC and its uncertainty by matching status](pairs.svg)

In Testing, 48 cases × 74 controls give 3,552 pairs. Each correctly ordered pair contributes one win and a tie half. The full forest improves on raw NEFL by .09276 across all pairs. **312.5 of the 329.5 extra net wins come from comparisons across tube types.** Such comparisons make up 55% of pairs. The share of the gain, 94.84%, is a decomposition of this sample's point estimate. It is neither an attributable fraction nor an estimate of chemical interference. The same person contributes many pairs. The figure resamples people.

A simple explanation is plausible. Among Training controls, mean NEFL differs by about 1.36 NPX between EDTA and heparin. The difference is similar for healthy controls only. Subtracting the Training control mean for each tube raises the Testing AUC from .8705 to .9398. This changes no same-tube ranking. Case mix, source country, age and normalization could all contribute. An interchange experiment on split specimens would isolate a collection effect much better.

## P52d · What survives the fairer comparison?

Both sides receive age, sex and tube. Results are AUC differences for 17 proteins versus NEFL. Brackets give descriptive whole-person bootstrap intervals conditional on the trained rules.

| Comparator | Forest | Penalized logistic |
|---|---:|---:|
| Testing, all pairs | +.0048 [−.0276, +.0412] | +.0138 [−.0115, +.0414] |
| Both NIH evaluation groups, all pairs | +.0169 [−.0143, +.0535] | +.0237 [−.0027, +.0558] |
| Both, same-tube pairs | +.0093 [−.0280, +.0527] | +.0253 [−.0091, +.0647] |

Against 49 EDTA neurological controls, the combined 15 EDTA cases gave a forest gain of **+.0469** [−.0204, +.1408]. The extra NIH set alone favors the panel by .0752 on same-tube pairs. All ten forest seeds have *negative* same-tube increments in Testing. The heparin logistic fit in the combined sets still favors the panel by .0241 [.0022, .0526]. The results are compatible with clinically important benefits in some presentations. These samples are too small to demonstrate equivalence. Many correlated contrasts were explored.

## P52e · Could the benefit concentrate at high specificity?

In Testing the average sensitivity over the empirical 95–100% specificity region increased by .087 [−.063, +.229] for forests and .047 [−.124, +.212] for logistic regression. Only the extreme few controls govern this region. Using separate thresholds targeting 95% specificity from out-of-fold Training predictions gave **41/48 detected and 3/74 false positives for each forest**. The corresponding logistic counts were 43 vs 41 detected and 3 false positives each. Equal totals need not mean the same individuals. Repeating the comparison with ages rounded at evaluation or rounded or floored throughout moved the overall Testing AUC by less than .001 in both forest models.

## P56c · Check the result in R at the specified caret version

Our independent R reader and the supplied fold convention yield the stated mtry of 11, an AUC of .9600 for the fixed panel and .9673 for NEFL with the same clinical inputs. Automatically generating fivefold CV repeated ten times gives mtry 2, .9465 and .9668. Over six runs varying folds, seed, row or predictor order, the panel always trailed the adjusted NEFL forest in Testing (−.025 to −.004), and always led in the extra NIH set (+.031 to +.075) and the combined EDTA neurological comparison (+.021 to +.068). These are correlated sensitivity checks on the same samples. Exact production order, environment and fitted objects are unknown.

**Impact and confidence.** P52a/b and P52e 5/10, P52c/d and P56c 6/10 for researchers choosing a reference model and recording sources. High confidence in the counts and conditional calculations, moderate in robustness to other reasonable models, low in transport to a new mimic comparison. A locked model showing reproducible incremental sensitivity at the same prespecified specificity across independent, source-balanced lower motor neuron referrals would raise the case for panel testing to 8/10. A matched split-tube experiment can address the source question separately.
