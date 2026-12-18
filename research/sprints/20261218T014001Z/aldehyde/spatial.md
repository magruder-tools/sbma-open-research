# P57h · Which parts of diseased muscle express Aldh3a1?

AI-assisted mouse RNA reanalysis · 18 December 2026 UTC · [P57 overview](README.md) · [Human comparison](human.md)

**Recommendation for SBMA muscle studies.** Include sarcolipin (Sln), a fusion marker (Mymk), myosin isoforms and measures of nerve supply alongside Aldh3a1. Preserve location. Sections of SOD1 G93A mouse muscle have much more Aldh3a1 than controls, but its distribution does not simply follow slow fibers or the strongest atrophy markers. A small cluster of co-occurring signals could reflect remodeling. It could also reflect mixtures of shrinking fibers and other cells in each spot.

**Impact 4/10.** High confidence in these counts, moderate in the within-section descriptions and low in biological specificity. Potential 7/10 if a matched human study can distinguish loss of nerve input, muscle remodeling and disease stage with within-person tissue, physiology and blood measurements. The spatial data alone do not establish which cells made a transcript, protein secretion, causal protection or an ALS–SBMA difference.

## More transcript in both stages, no clear age gradient

At 15:29 we forecast higher, heterogeneous Aldh3a1 in later muscle and proposed comparing Ankrd1, oxidative versus glycolytic markers and Mymk within sections. Stage evidence is weak. Normalized counts overlap and the group medians actually fall from 18.56 to 16.34. Pooling by total molecules reverses the sign of that small difference.

| Mouse section group | Sections | Total Aldh3a1 molecules | Per million, pooled | Per million by section |
|---|---:|---:|---:|---|
| WT days 75 and 150 | 2 | 6 | 0.32 | 0.21, 0.42 |
| SOD1 day 75 | 3 | 506 | 14.38 | 9.72, 18.86, 18.56 |
| SOD1 day 150 | 2 | 249 | 17.42 | 19.99, 12.69 |
| Young, 5 months | 3 | 2 | 0.14 | 0.26, 0.19, 0 |
| Old, 24 months | 4 | 4 | 0.36 | 0.36, 0, 0.69, 0.33 |

The first three rows are [GSE271011](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE271011), GSM8367223–29. [Ruggieri et al.](https://doi.org/10.1016/j.celrep.2024.115123), Fig 2–3 and “Spatial Transcriptomics library preparation and analysis” in the [institutional PDF](https://iris.uniroma1.it/retrieve/312e38d0-cf2c-4636-a8c5-9e26c7160eee/Ruggieri_Polyamine-Metabolism_2025.pdf), describe tibialis anterior and extensor digitorum longus from 2 control and 5 SOD1 mice. Both WT sections share a capture slide ID with only two of the SOD1 sections. Even those two SOD1 sections show 9.72 and 19.99 per million. Only one control per age. These are cross-sectional.

The last two rows test the 15:45 aging extension in a separate experiment, [GSE308816](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE308816). [Methods and key resources](https://pmc.ncbi.nlm.nih.gov/articles/PMC13474089/) give n=3 young and 4 old mice, matching seven matrices across **four** GEO sample records. We used every filtered matrix. The older group shows little evidence of a comparable Aldh3a1 increase even though Eda2r runs 7.58–23.24 versus 2.25–4.71 per million. Low counts limit interpretation. The aging paper also reuses the other spatial data and adds no independent SOD1 replication.

## A spatial signal beyond a fiber-type explanation

For each SOD1 section, correlate fractions of all unique molecular identifiers (UMIs) at each spot, weighting by total UMIs. Recompute deviations around **local** expression rates in tiles of 6 array rows by 10 columns (roughly 30 spots before masking), then give each mouse equal weight. Standard single-cell inferences do not apply. Spots mix cells and are spatially dependent. Only 53–152 spots per SOD1 section registered Aldh3a1. The highest single-spot count was six.

| Other transcript | Mean whole-section r | Mean local r | Range of local r across five mice |
|---|---:|---:|---:|
| Ankrd1 | +.046 | +.014 | −.038 to +.055 |
| Myh7 | −.014 | −.007 | −.031 to +.041 |
| Myh2 | +.003 | +.007 | −.052 to +.056 |
| Myh4 | −.061 | −.061 | −.105 to −.022 |
| Mymk | +.092 | +.069 | +.031 to +.118 |
| Eda2r | +.113 | +.058 | +.003 to +.116 |
| Chrng | +.113 | +.084 | +.018 to +.135 |
| Runx1 | +.124 | +.077 | +.027 to +.138 |
| Myog | +.115 | +.067 | +.010 to +.163 |
| Ckm | −.070 | −.088 | −.115 to −.065 |
| Sln | +.173 | +.124 | +.053 to +.219 |

**Exploratory screen at 15:48.** Among 4,476 other uniquely named genes with ≥100 UMIs in each section, Sln ranked first by mean whole-section correlation, first after centering within sequencing-depth deciles and fourth locally. Eda2r ranked 34th globally and 125th locally. Sln already features in Ruggieri Fig 3A and in [previous SBMA research](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902403/) Fig 3 and Fig S5. Its association here does not restore a [universal SLN claim](../../../molecular-evidence/README.md#me-07--earlier-broad-nmrk2-and-sln-hypotheses-have-been-weakened).

**Try to break it.** Select the strongest gene on four mice and rank it in the fifth. The global winner varies among four genes. Held-out ranks range from 37 to 405. Sln stayed positively associated under six tile definitions and after omitting any one primary tile. The mean local correlation fell to .109 when excluding the 100 most abundant genes, mitochondrial genes, muscle markers and focus genes from the denominator. Controlling directly for tile, log depth, 11 mature-muscle transcripts and four nonmuscle markers gave .091. Adding six more transcripts related to denervation and fusion gave .083 (.008–.131). That adjustment may remove genuine biology. It cannot correct for all differences in cell composition. Eda2r fell to .031 on this last test. A high rank can coexist with modest correlations.

## A revealing disagreement between two acute injury sections

At 15:45 we checked an older experiment after seeing a low Aldh3a1 reading at day three in the newer one. Both give low readings. Several other transcripts disagree sharply.

| UMI per million | Older WT | Older day 3 | Older day 30 | Newer day 3 | Newer day 30 |
|---|---:|---:|---:|---:|---:|
| Aldh3a1 | .35 | .40 | 0 | .20 | .18 |
| Ankrd1 | 6.71 | 4.81 | 9.14 | 2,337.73 | .53 |
| Myog | 1.66 | 1.90 | 2.39 | 595.44 | 1.24 |
| Chrng | .17 | 0 | .21 | 93.77 | 0 |
| Eda2r | 2.96 | 3.41 | 1.97 | 57.08 | 1.24 |
| Fbxo32 | 99.40 | 218.44 | 71.21 | 433.59 | 89.40 |
| Trim63 | 129.20 | 220.24 | 123.12 | 526.34 | 125.23 |

[D’Ercole et al.](https://doi.org/10.1016/j.celrep.2022.111861) · [paper](https://iris.uniroma1.it/retrieve/2d8b6422-f74e-4423-a88e-5302c6718399/D%27Ercole_Spazially_2022.pdf) · [GSE198596](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198596), GSM5953270–72. The text citing Fig S4A reports denervation by neuromuscular junction staining. The atrogene peaks in Figs 5C–D and text citing S4E are directionally consistent with our reanalysis. The small changes in Ankrd1 and Myog merit a separate check. The day-three file internally identifies library Crush3D_B1. No mismatch established. We did not verify a direct link to the individual stained tissue. [GSE281403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281403), GSM8619941–42, supplies later biological replicates in the Ruggieri study. Each cell of the table is based on a single section. Timing, uptake of injury, muscle mixture, protocol and section depth could all differ. Neither pooling nor selecting a preferred replicate would resolve this.

**Next check.** Link the exact section and adjacent histology, strength, stimulation or motor unit measurements. Distinguish loss of input from an atrophy response. Check repeated muscle samples during progression and after injury before interpreting plasma differences.

## Replay

Python 3.12 with pandas 2.2.3, NumPy 2.5.5, SciPy 1.17.0, h5py 3.16.0 and threadpoolctl. In this directory, with about 130 MB scratch space for study inputs and results, run

```bash
mkdir -p inputs sections
python -c "from pathlib import Path; from spatial_input import fetch; fetch(Path('inputs'))"
python spatial_input.py inputs sections
python spatial.py inputs sections
python spatial_sensitivity.py inputs sections
```

[Input specification with SHA-256](spatial_input.py) · [Spatial calculations](spatial.py) · [Post-selection tests](spatial_sensitivity.py). GEO series raw TAR for GSE271011 and individual H5 attachments for the other three series. The scripts verify all filtered barcodes exactly match in-tissue positions on both versions of the coordinate files and cross-check the sparse and direct residual calculations for the marker panel. Locations were tested only in SOD1. The marker panel summaries are generated as CSV. The three ranking CSVs use the intersection across all five mice. No individual spot maps, tissue images or count matrices are redistributed.
