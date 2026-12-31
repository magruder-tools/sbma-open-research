# Walking distance and functional decline tell a different story from final status

**The question that matters for tracking is whether people who lost more S1P also lost more function.** The plots from one 21-person study give little evidence for a parallel loss of walking distance. The strongest remaining question involves respiratory function. The estimates are too imprecise to establish a difference between endpoints.

[Original study](https://doi.org/10.3988/jcn.2025.0556) · [Respiratory analysis](README.md) · [Walking question](walking-plan.md) · [Source manifest](sources.tsv)

## Who appears in the walk plots?

The Discussion on pages 335–336 explicitly acknowledges incomplete walking tests in four faster-progressing patients. The text alone leaves unclear how partial tests, zero distances and absent tests entered each analysis. There are 12 plotted positive distances from the slower group at both visits. The faster group provides eight at baseline and five at follow-up. The reported r and p values agree with 20 and 17 observations respectively. A positive distance need not mean the full six minutes were completed.

| Faster group | Plotted mean, m | Additional zeros | Mean including zeros, m | SD including zeros, m | Table 1 mean ± SD, m |
| --- | ---: | ---: | ---: | ---: | ---: |
| Baseline, S3D left | 260.33 | 1 | 231.40 | 140.95 | 231.39 ± 141.04 |
| Year three, 5D left | 266.84 | 4 | 148.24 | 151.68 | 148.33 ± 151.79 |

The striking part is how the positive-distance mean can rise while the nine-person mean falls by 83 m. The people represented in the two positive-distance means differ. Neither mean alone describes the changes of those still able to walk. The zero convention is a reconstruction that closely matches Table 1 and its reported baseline range starting at zero. It cannot establish that any individual lost ambulation. See the [checks in all four panels](results/walk_checks.csv).

| Association of absolute S1P change with… | Observations | Estimated r | Rank correlation |
| --- | ---: | ---: | ---: |
| Final distance in the positive-distance sample | 17 | 0.462 | 0.480 |
| Change in distance, positive at both visits | 17 | 0.155 | 0.115 |
| Final distance including zeros | 21 | 0.326 | 0.364 |
| Starting distance including zeros | 21 | 0.318 | 0.272 |
| **Change in distance including zeros** | **21** | **0.102** | **0.051** |

Final and initial distances carry similar associations with the blood change. Subtracting the initial distance leaves little correlation in this sample. Adjusting both variables for initial S1P and distance gives a partial r of about 0.282. The ordinary raw change correlation has a descriptive Fisher interval of about −0.34 to 0.51. This is an uncertain estimate. [All comparisons](results/walk_associations.csv) include omission checks.

**Practical consequence.** For an independent study, prespecify how to distinguish a partial test, inability to start, clinical deterioration, and an administrative absence. Report the transition to inability to attempt alongside change in distance among those able to attempt. Simply deleting zeros changes who is represented.

## How much depends on matching?

- **Without pairing distances.** Using the center readings and printed summaries, every permissible pairing of the distance distributions within the two groups gives an outer range of roughly 0.029 to 0.148 for the zero-inclusive change correlation. At ±2 ng/mL per S1P line endpoint and ±2 m per distance the conservative interval widens to 0.005 to 0.299. At ±5 ng/mL and ±3 m it reaches −0.172 to 0.540. This check deliberately discards information. [Bounds](results/walk_bounds.csv)
- **With both graphs at each visit.** At ±5 ng/mL per S1P line endpoint, ±5 ng/mL per plotted horizontal value and ±3 m vertically there is only one layout satisfying the compatibility screens. An outer range allowing further movement of every value is −0.062 to 0.264. At ±10 ng/mL per line endpoint there are two layouts per visit and the corresponding range is −0.149 to 0.328. [Bounds](results/walk_joint.csv)

These are image assumptions, not population intervals. They rely on the correct group colors, scales, observations and interpretation of zeros. A separate [methods note](walking-methods.md) gives both derivations.

## How much depends on the progression cutoff?

The paper explains why it used a decline greater than three ALSFRS-R points. No validated rate cutoff was claimed. With the independently fitted Fig. 4 trajectories, the estimated fast-minus-slow difference in percentage change in S1P is largest at that split among the five tested.

| Decline over three years | Faster group | Difference, percentage points | Descriptive 95% Welch interval |
| --- | ---: | ---: | ---: |
| More than 2 points | 12 | −19.6 | −52.1 to 12.9 |
| More than 3 points | 9 | −29.3 | −57.6 to −1.0 |
| More than 4 points | 6 | −15.4 | −43.8 to 13.1 |

Three observations move groups in either direction. These comparisons reuse the same small sample. They do not show that a cutoff was chosen to maximize the effect. With no split, the correlation of absolute S1P change with ALSFRS-R change is about 0.229, and that of percent S1P change with ALSFRS-R change is 0.233. The partial r after accounting for both baseline measurements is 0.099 for absolute change. Starting S1P against later ALSFRS-R change gives r ≈ 0.018, consistent with [earlier bounds](../../../biomarker-cross-checks/results/clinical_bounds.csv).

### An additional check on muscle injury

Lower S1P at follow-up correlated with higher serum creatine kinase (CK) at follow-up in the paper (Spearman ρ = −0.451). The estimated correlation between the two **changes** is weakly positive (Pearson r ≈ 0.157, rank correlation ≈ 0.262), with partial Pearson r ≈ −0.121 after accounting for both starting values. The sign is unstable across questions. A single CK value is affected by muscle mass as well as injury. The evidence here cannot identify the source of plasma S1P.

### A reproducibility question

Ordinary linear models predicting final S1P from progression group, the indicated baseline functional measure **and starting S1P** closely reproduce Table 2. For the walking model the closest of the tested specifications uses 20 positive baseline distances.

| Baseline measure | Published fast minus slow (ng/mL) | Reconstruction with starting S1P | Reconstruction without starting S1P |
| --- | --- | --- | --- |
| ALSFRS-R, n = 21 | −95.6 [−225.6, 34.4] | −95.7 [−225.6, 34.2] | −97.8 [−229.6, 34.1] |
| Walking distance, n = 20 | −129.8 [−277.0, 17.4] | −130.0 [−277.2, 17.1] | −142.2 [−286.3, 1.9] |

This is a clue about the model specification. Numerical agreement cannot identify the authors' code uniquely. The Methods specify the baseline functional covariates but leave the inclusion of starting S1P unclear. Ask for the exact formula and counts, especially whether zero or partial walks were included. Both published intervals cross zero.

[Cutoffs](results/cutoffs.csv) · [Score model](results/score_adjustment.csv) · [Walking models](results/walk_adjustment.csv) · [All functional and CK associations](results/function_associations.csv) · [Image checks](results/function_checks.csv) · [Extraction sensitivity](results/function_sensitivity.csv)
