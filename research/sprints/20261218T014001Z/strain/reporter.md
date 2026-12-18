# How much evidence is one reporter fragment?

**X13a–b · 18 December 2026, 06:46–07:00 UTC · AI-assisted, preliminary.** Public mouse libraries from [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539), SRR17582218–29. [Primary paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC9902531/) Figs. 6c–e and 7. See [M05c for marker definitions, sample key and separate positive controls](../archive-check/).

**For reanalysis, verify the sample map before drawing any disease contrast.** The only saline human-AR fragment has support from both ends, strengthening the sequence call. It is still one fragment. A small technical contribution could plausibly account for the two saline singletons. A contribution of that scale would leave most of the nominal treatment group's reporter and human-AR signal unexplained.

## X13a · Observed fragments

At 06:46, after seeing R1, we expected zero or one of the two saline fragments to have a matching pair in another library and examined mate support. We rescanned 450,000 pairs per file, 5.4 million in total. Counts below include either end. Parentheses give the subset with both ends positive.

| Nominal label | Libraries | Human AR | GFP family | Mouse Ar |
|---|---:|---:|---:|---:|
| W, wild type | 4 | 184 (164) | 466 (377) | 1 (1) |
| D, saline | 3 | 1 (1) | 1 (0) | 55 (42) |
| T, treated | 5 | 222 (196) | 71 (55) | 139 (123) |

The D human-AR call is in **SRR17582226**. The GFP-family call in **SRR17582228** passes the longer 30-amino-acid criterion in R1. Neither had an exact same-orientation match of the two 151-base ends together in any other file in these prefixes. This addresses one local-duplicate hypothesis. A read directed into only one file could leave no matching pair elsewhere. The absence of a match cannot establish origin. In T, SRR17582225 had no GFP hit despite 31 human-AR and 24 mouse-Ar fragments. The other T counts were 6, 21, 38 and 6 for GFP.

The [original scanner](../archive-check/src/reporter_check.cpp) uses at least two nonoverlapping exact 31-base matches on a single end for AR, excluding mouse transcriptome windows from the human set. It checks six reading frames for an exact GFP-family run of at least 18 amino acids. These filters address marker identity only. They do not distinguish constructs, prove genotype or measure delivery. Both ends can cover the same insert sequence. The full-pair match check is exhaustive within these prefixes because an exact copy also passes the same deterministic marker rule. The separate one-end field searches only among pairs with some marker. Each first-8-MiB R1 count was checked against the original. The larger prefix overlaps earlier R1 checks and [X12j–k](spatial.md).

[Counts by end, library and block](results/x13_support.csv) · [Recurrence](results/x13_recurrence.csv)

## X13b · Conditional scale and a selected zero

**Post hoc.** After seeing the table we predicted that the D singletons would be compatible with scaling W counts by the A/J-like ratios in a separate block of the same sequencing files. Assume equal read depth, transfer proportional to W abundance, and for illustration no other contribution.

* D has three libraries. The expected human-AR count is 3 × (184/4) × 0.003331 = **0.46** and the expected GFP-family count is **1.16**. Poisson probabilities of exactly one are 0.29 and 0.36. The [stricter strain-marker definition](predict.md) gives means 0.49 and 1.24. Genuine low expression could fit too.
* In T the corresponding means are **0.33 and 0.83**, using 0.001418 and five libraries. The observed 222 and 71 are far larger. This calculation does not support dismissing T as a consequence of this trace alone.
* Conditional on 71 GFP-family fragments assigned with equal probability to each of five T libraries, the chance of zero in a specified one is (4/5)⁷¹ = 0.000000132. With probability proportional to human-AR counts, it is 0.000023 for SRR17582225. The library was highlighted after seeing the data and the other four T files differ greatly.
* Allowing heterogeneity makes the zero less surprising. Fit independent gamma-distributed rates using the other four libraries. Estimate the rate variance by subtracting expected Poisson variance from observed variance of rates, truncating at zero. Mix Poisson counts over those fitted rates. The estimated zero probability is **2.3%** at equal depth, **7.4%** with human AR and **3.7%** with mouse Ar as exposure. Four estimates cannot define reliable tails. Variable expression, mapping and selection preclude an inference of failed delivery.

[Transfer illustrations](results/x13_scale.csv) · [All leave-one-out zero checks](results/x13_zero.csv). The transfer ratios came from a model that already failed a symmetry check. They are scale comparisons, unsuitable for correction.

**Impact 4/10 each** for teams weighing low-count marker evidence. High confidence in the observed counts under the stated rules and arithmetic. Low confidence in a single transfer mechanism or rate. The next useful evidence would link specimen, genotype, expression, library indexes and sequencing runs.

## Reproduction

Use a fresh cache or reuse the [X12k](spatial.md) cache. The first program also retrieves the [M05c references](../archive-check/results/marker_reference_inputs.tsv) and mouse transcriptome. It requires C++17, zlib, Python, NumPy, pandas and requests. The second uses SciPy, the first program's output and the checked-in [X12g ratios](results/x12_symmetry.csv).

```sh
python3 -B src/marker_pair.py /path/to/cache /path/to/references /path/to/marker-results
python3 -B src/marker_scale.py /path/to/marker-results
```

[Paired scan](src/marker_pair.py) · [Scale calculations](src/marker_scale.py)
