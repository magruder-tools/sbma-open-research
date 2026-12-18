# R15 and R16a | Source and calculation notes

AI-assisted, preliminary · 18 December 2026 UTC · [Findings](README.md)

We inspected the article text and relevant spreadsheets directly. These comparisons use published assay summaries. No individual values are provided. The experiments test different properties. Within each, technical and exposure conditions on the same specimen source are dependent. Many proteins share the same cells and donors. The selected groups overlap. The exports include exploratory strata, cutoffs and failed checks, with no assumption of independent tests.

### Input files

Keep the original workbooks. Rename as below. File hashes for the external panels are in [sources.py](sources.py).

| File | Source and locator |
|---|---|
| data.xlsx | [Tebbenkamp et al.](https://insight.jci.org/articles/view/176383), [Fig2 B.D+Fig3 A3:H5864](https://df6sxcketz7bb.cloudfront.net/manuscripts/176000/176383/jci.insight.176383.sdval.xlsx). [Site and count caveats](../). |
| sun.xlsx | [Sun et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10567551/), [ST3 and ST25](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM3_ESM.xlsx), [supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC10567551.1/41586_2023_6592_MOESM1_ESM.pdf) printed p. 33 and Fig. S14. ST3 B:F contains ID, target, panel, gene and accession. ST25 B, D, F, H and J supply the base and four incremental variance terms. |
| hem.xlsx, candia5.xlsx | [Candia et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12053949/), Figure 1, Statistical Methods and discussion of Supporting Figure 2. [Data 6](https://pmc-oa-opendata.s3.amazonaws.com/PMC12053949.1/pr5c00069_si_011.xlsx) B:D, F, H, J. [Data 5](https://pmc-oa-opendata.s3.amazonaws.com/PMC12053949.1/pr5c00069_si_010.xlsx) B, F, H, J, L, N. Fifteen donors, 90 Olink and 85 SomaScan samples. |
| 13383461_18.xlsx, 13383461_20.xlsx, 13383461_24.xlsx | [Tatsumi et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13383461/), plasma Results, Fig. S6, [S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13383461.1/12014_2026_9604_MOESM18_ESM.xlsx) D3:H30, [S5](https://pmc-oa-opendata.s3.amazonaws.com/PMC13383461.1/12014_2026_9604_MOESM20_ESM.xlsx) D4:T972 and [S10](https://pmc-oa-opendata.s3.amazonaws.com/PMC13383461.1/12014_2026_9604_MOESM24_ESM.xlsx) D4:N24. |
| 6835559_3.xlsx | [Geyer et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6835559/) and [Table EV2](https://pmc-oa-opendata.s3.amazonaws.com/PMC6835559.1/EMMM-11-e10427-s003.xlsx), C10:C39, C48:C77 and C89:G119. Match single gene names to assay names. G > 0 in the last section means enriched in plasma vs serum per B84. |
| 12992542_2.xlsx | [Zhang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12992542/) and [S1](https://pmc-oa-opendata.s3.amazonaws.com/PMC12992542.1/41597_2026_6792_MOESM2_ESM.xlsx), membrane and cytoplasmic extract sheets A, C, H, K and L. Use reviewed, High and at least one unique peptide, rank by peptide-spectrum matches. |
| 8196183_2.xlsx | [Huang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8196183/), Supplementary Figure 1 and [Datafile 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC8196183.1/41598_2021_91661_MOESM2_ESM.xlsx), A, N and O. Their integrated proteomes cover six cohorts and 22 healthy subjects. N counts subjects reporting a protein. It is a proxy for detection frequency. |

### Rerun

Use Python 3.12, numpy 2.5.5, scipy 1.17.0, pandas 2.2.3, openpyxl 3.1.5, with [context](../context/) and [diagnostics](../diagnostics/) as sibling directories. Place the files other than the first three in a directory called external.

    python -B sources.py data.xlsx sun.xlsx hem.xlsx external
    python -B blood.py data.xlsx sun.xlsx hem.xlsx external
    python -B comparisons.py data.xlsx sun.xlsx hem.xlsx external

Use R10’s 2,914 targets matched to ST3, then retain 2,897 unique single 6- or 10-character accession strings. Of these, 1,449 are on II panels and absent by ID, name, gene and accession from the original Olink experiment. When a target has multiple aptamers use their median experimental coefficient. The 1,152 covered new targets lack an alias in the original panel. Ambiguous multi-target strings are excluded from matching. The Candia experiment and the two SBMA cohorts recur in multiple results. The R14 exposure comparison uses all 1,458 earlier-panel matches. The added accession filter leaves 1,448 in R15.

[Holdout](holdout.csv) and [cross-platform check](overlap.csv) use the experimental H and freeze–thaw coefficients. The [table audit](audit.csv) recounts the fold thresholds using nominal P, with “moderate” including large. [Results](groups.csv) distinguish unlisted targets from neutral ones within each table. [Shortlist](shortlist.csv) includes 40 concordant, six discordant passing detection and two more discordant failing it. nih and ucl identify original rows. ix gives the first aptamer row. The large-change columns use +1 for increased, −1 decreased, 0 neither, 2 conflicting and blank for unavailable.

[Extremes](extremes.csv) covers every listed covariate’s top, bottom and nearest-zero hundred. [Joint checks](partial.csv) residualize both ranked variables on the indicated other ranks and panel and dilution dummies where listed, using complete cases. Membership on a source list counts as one and absence as zero, without interpreting absence as a negative exposure test. [Within H](within.csv) and [intersections](intersections.csv) stratify the original panels by ascending quintiles of H. [Variance contributions](sources_of_variation.csv) gives the 48 selected assay matches. The term diffd denotes the NIH minus UCL gap and diffz divides by the root sum of squared standard errors.
