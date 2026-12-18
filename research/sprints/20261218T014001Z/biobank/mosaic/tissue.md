# G18 · Can muscle mosaicism be dated from age at examination?

AI-assisted exploratory analysis, 18 December 2026, 04:06–04:28 UTC. **Repeat length remains associated with the degree of tissue mosaicism after allowing for age. The reported age correlations cannot tell when the differences arose.**

[Tanaka et al., AJHG 1999](https://pmc.ncbi.nlm.nih.gov/articles/PMC1288267/), Methods, Figure 4 and Discussion, examined 20 people with SBMA. Their mosaicism score counts peaks longer than the main peak using a height threshold above 5% of the main peak. The age variable is age at examination. They found substantial heterogeneity in muscle and skin compared with blood. The tissue pattern tracked androgen receptor expression better than pathological severity. They favored an early developmental origin with limited postnatal change, citing the marginal age results, cell turnover and comparisons across muscles.

## What the published correlations require

Use the [matched correlation bounds](methods.md) with tissue score as outcome, CAG length as the stronger predictor and age as the weaker one. Assume the two Pearson correlations use the same samples within each tissue. Let u be the unreported correlation between age and repeat length in those samples.

| Tissue | n | Score vs length | Score vs age | Minimum length partial r after age | Worst nominal P for length | Age partial r at u = 0 | Age P at u = 0 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Muscle | 17 | .764 | .344 | .727 | .00143 | .533 | .0335 |
| Skin | 10 | .715 | .134 | .709 | .0326 | .192 | .621 |

With either correlation shifted by up to .0005 for rounding, the worst nominal P for length stays below .00146 in muscle and .0328 in skin. The reported marginal muscle age P is .178. The usual two-sided t test with r = .344 gives .1764, slightly outside what nearest-digit rounding alone explains. Widening uncertainty in both correlations by .002 still leaves the worst muscle length P below .0016.

**An age signal could be masked.** For muscle, a positive adjusted age association would pass nominal .05 whenever u is below +.0305 in its feasible range of −.343 to +.869. At u = −.10 the partial r is .655 with P = .0059. At u = .450 it is near zero. For skin the corresponding .05 crossing requires u below −.408. At a stricter .0125 the two cutoffs are −.062 and −.483. These are sensitivity thresholds, not tests with observed u. [All thresholds](tissue.tsv).

[Rhodes et al., Brain 2009](https://doi.org/10.1093/brain/awp258), Discussion, report an inverse relationship between CAG size and age at evaluation in another cohort. This makes a negative value worth testing. Transferring its sign to Tanaka would be unjustified. Small samples, count outcomes with ties, selection for biopsy or autopsy, survival and possible tissue overlap limit the nominal tests. An exploratory check of [Ni et al.](https://doi.org/10.1371/journal.pone.0122279), Table 1, was set aside. Age at diagnosis differs from age at sampling, and the printed mean ages differ by 6.8 years versus a reported 6.6-year mean interval.

Even a measured positive adjusted association would be cross-sectional. Stable early differences associated with recruitment age and later accumulation can yield identical correlations. At fixed repeat length, two standardized residuals can share a factor present from early life. Alternatively one can depend linearly on the other plus independent noise. Either model fits any residual correlation strictly between −1 and 1. Resolving timing would need repeated measures in comparable cell populations, stable measurement controls and follow-up that tracks losses. Low average signal in bulk central nervous system tissue cannot rule out a high signal in a rare cell type.

## Four distinctions that matter

* **Dominant repeat size and secondary peaks.** [Nakajima et al.](https://pubmed.ncbi.nlm.nih.gov/8293617/) and [Watanabe et al.](https://doi.org/10.1111/j.1399-0004.1996.tb02367.x) reported similar repeat counts across muscle and blood. Stable size calls can coexist with variation in less abundant peaks. In the [UK blood study](README.md) an amplification control supported excluding peaks shorter than the main one. Such controls do not quantify every length-dependent measurement error.
* **Count and area.** With equal peak widths and shapes, four larger peaks at 4% of the main peak give UK MI .16 and Japanese count zero. A single 7% peak gives MI .07 and count one. The two scores can reverse rankings. This is an arithmetic example, with no assumption that the studies observed those profiles.
* **Internal interruptions and a terminal glutamine codon.** [Fratta et al., Neurobiology of Aging](https://doi.org/10.1016/j.neurobiolaging.2013.07.015), Results and Table 1, detected no interruptions in 40 UK cases with 40–53 repeats or 93 controls. At perfect detection with independent, representative draws the [one-sided 95% upper limit](interruptions.tsv) in comparable cases is 7.22%, rising to 14.43% at 50% sensitivity. The case data do not cover lengths 38–39. [Stevanovski et al.](https://doi.org/10.1126/sciadv.abm5386), “Resolving STR diversity,” later reported an AR CAA interruption in a mixed long-read cohort (n = 1 occurrence). The aggregate statement does not establish that the call was on an expanded disease allele, its exact location or a phenotype effect. Distinguish internal changes from the usual terminal CAA and state whether counting consecutive CAGs or all glutamines, as in [Sasako et al.](https://doi.org/10.1210/clinem/dgae302). A rare interruption and a change in the distribution of lengths across cells are separate questions.
* **Other AR repeats.** [Bertolin et al.](https://doi.org/10.1111/ene.13001), abstract, found no detected clinical association for the separate polyglycine tract or its haplotypes with polyglutamine in 159 patients. That limits a broad modifier claim without ruling out a small effect. The pooled long-read agreement in [Morandi et al.](https://doi.org/10.1093/nargab/lqag117) spans several disorders. It cannot calibrate tissue mosaicism in SBMA.

The targeted literature search used aggregate findings only. No participants were linked between studies. The two UK studies may overlap. [Reproduction](methods.md) · [Forecasts](forecasts.txt) · [Source ledger](sources.tsv)

**04:27 UTC · Search limit.** [Hu et al., preprint](https://doi.org/10.1101/2025.11.13.25340159), Results, used AR in a Dutch sizing benchmark. The separate pooled aging score concerns autosomal loci. The main article did not supply a verified AR-specific coefficient for the tissue question and we could not check the relevant supplementary archive.

**Current impact 5/10** for interpreting whether age has been ruled out. **Potential 6/10** if matched age and repeat-length information changes the design of longitudinal tissue studies. High confidence in the conditional bounds, low in any particular biological timing model.
