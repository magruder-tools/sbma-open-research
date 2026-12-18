# B06a · An external check on the androgen index scale

*18 December 2026 · Post hoc, AI-assisted. Located while checking an unrelated body-composition question after the Ulm analysis.*

[Kawase et al., European Journal of Neurology 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/#ene70457-tbl-0001), biochemical methods and Table 1, give the same numerical reference of <138 U·nmol/L² for the androgen sensitivity index (ASI), the product of luteinizing hormone (LH) and testosterone.

| Japanese cohort | T, nmol/L | LH, IU/L | ASI, U·nmol/L² |
|---|---:|---:|---:|
| Men with SBMA, 109 enrolled | 28.2 ± 14.2 | 5.4 ± 3.1 | 158.5 ± 120.5 |
| Healthy men, 21 enrolled | 23.5 ± 11.9 | 4.2 ± 2.8 | 110.6 ± 113.4 |

The ASI comparison had reported p=.09. If each group’s three summaries used identical measured subsets, the covariance with divisor n is mean(ASI) − mean(T) × mean(LH). It remains positive under rounding in both groups, 4.49–7.95 and 10.46–13.33 respectively. The paper does not separately give the three paired sample counts here. This contextualizes the units and direction of association. It cannot resolve the pairing, classification or clinical phenotype in Ulm.

Run [japan.py](japan.py) with Python 3 to reproduce the calculation. [Source XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC12676183.1/PMC12676183.1.xml) SHA-256 `4bee17d601ad28832eea8e10cc3ed327dbf1cbc01b402437aad3f859f64dc0e1`.

**B06a · 06:16 UTC verification.** Current impact **3/10**. High confidence in the conditional arithmetic after checking the article and rerunning the calculation. This gives reviewers a comparison for the units used in [the Ulm report](README.md). The smallest useful addition would be the paired denominators and a unit-checked tabulation of index values above the cutoff. This is the same Japanese series used in the bone analyses.
