# S1P and breathing in SBMA

**A reason to check stored samples, with little support yet for using a single blood test to predict decline.** A new reading of four published plots suggests that plasma sphingosine-1-phosphate (S1P) and forced vital capacity (FVC, % predicted) tended to move together over three years. The strength of that relationship depends on the question. Independent confirmation is needed.

This is an exploratory reconstruction of [Jung, Seok et al., J Clin Neurol 2026, 22, 327–337](https://doi.org/10.3988/jcn.2025.0556) and its [Supplementary Fig. 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13161591.1/jcn-22-327-s003.pdf), licensed [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). The authors did not supply individual observations or verify the analysis. The estimated correlations below are derived from the graphs. The paper reports the first row rounded to 0.572.

| Question | Approximate Pearson r | Rank correlation | Range omitting one observation |
| --- | ---: | ---: | ---: |
| S1P change and final FVC, all available at follow-up (20) | 0.573 | 0.607 | 0.494 to 0.705 |
| Same question among apparently paired observations (19) | 0.579 | 0.641 | 0.502 to 0.709 |
| **Did both measures change together?** (19) | **0.422** | **0.282** | **0.217 to 0.482** |
| Did starting S1P predict FVC change? (19) | −0.128 | −0.120 | −0.326 to 0.062 |
| Did S1P change relate to final FVC among people with similar starting S1P and FVC? (19) | 0.544 | 0.580 | 0.427 to 0.683 |

For the last row the two variables were each residualized on the two starting values. The rank column ranks every variable before this calculation. All omission ranges are for Pearson correlations. The descriptive Fisher interval for the raw change correlation spans roughly −0.04 to 0.74 even before allowing for feature selection or plot error. The association is compatible with a broad range of effects. This analysis does not estimate a treatment effect, establish a biomarker or identify a mechanism.

### Why 19 matters

Both visits show 20 FVC readings, including 12 from the slow and eight from the fast ALSFRS-R progression group. The study included 12 and nine, respectively. Two panels plot the **same final S1P** against the two visits' FVC. Their horizontal distributions within the smaller group are inconsistent with identical sets of observations at the two visits. The four panels together support 19 complete pairs and two different missing FVC values, conditional on the axes, grouping and reading assumptions below. Only the original team can verify this.

### How to read the difference

Among the 19, S1P change already correlates about 0.22 with starting FVC. The final-visit comparison mixes this with change. Subtracting starting FVC imposes a coefficient of one on that measurement. A regression can instead estimate that coefficient and also adjust for starting S1P. With both starting values included, replacing S1P change by final S1P gives essentially the same partial Pearson correlation (0.543 versus 0.544). The equality is algebraic with exact data. A good fit here cannot tell us how well a baseline test would forecast decline.

About 0.25 remains of the raw correlation after allowing separate means for the two progression groups. Group membership itself uses future ALSFRS-R change. This is a descriptive check on between-group differences and would be inappropriate as a prospective predictor. The smaller group has just seven apparent pairs.

[Missing outcomes, held-out estimates and an independent reading of Fig. 4](stress.md)

[Which walking observations count? Functional scale, CK and the model formulas](mobility.md)

[Blood cells, treatment, sample handling and an external comparison](context.md)

### Reproduce and challenge

1. See the [original question](plan.md), [method and assumptions](methods.md) and [source checksums](sources.tsv). Obtain the two public PDFs under their original filenames from the links in the manifest.
2. Use Python 3.12 with assertions enabled and the versions in [requirements.txt](requirements.txt). From this directory run the following, substituting local directories.

```sh
python3 -m pip install -r requirements.txt
python3 check.py /path/to/source-pdfs /path/to/new-results
```

3. Compare the [panel checks](results/panels.csv), [correlations](results/associations.csv), [covariance cross-check](results/covariance.csv), [coordinate sensitivity](results/sensitivity.csv) and [image threshold sensitivity](results/chroma.csv). No patient-level files or source images are distributed.

**The shortest check for the investigators.** Report the number with both FVC readings, the 4 × 4 sample covariance matrix of S1P and FVC at the two visits in those same people, and the range of the two change correlations after omitting one observation at a time. That would replace the main image assumptions with aggregate measurements. Information on missing visits, blood counts, storage and treatment changes would help interpret any remaining association.
