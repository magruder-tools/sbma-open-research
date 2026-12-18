# H05 | Which units go with 64%?

AI-assisted, preliminary · 18 December 2026, 08:55–09:52 UTC · **Source audit, failed prediction and hypothetical calculation** · [H01](../) · [B06](../../hormones/)

A French national protocol and a later English paper each say 64% had a high androgen sensitivity index (ASI). The two passages give different units for total testosterone (T). Both cite the same 2002 report. **Neither passage gives the cutoff in the units printed beside it.** The practical fix for evidence tables is to keep the numerical threshold, both units, assay, sample time, denominator and target population together.

## H05a–b | What changed between versions

* [French health authority, scientific rationale](https://www.has-sante.fr/upload/docs/application/pdf/2017-06/dir128/pnds_maladie_de_kennedy_-_argumentaire.pdf#page=11), June 2017, p. 11 §6.2.1. Luteinizing hormone (LH) in “UI” with volume unspecified, T in nmol/L. We inspected the original French text. We expected the English units to have been there already. They were not.
* [English article, Extra-neurological involvement](https://pmc.ncbi.nlm.nih.gov/articles/PMC7149864/#FPar3), endocrine paragraph and reference 22. LH in mIU/mL, T in ng/mL, with strong language about disease specificity. The 64% is a frequency in cases. Specificity would require defined controls and a matching rule. Table 1 and text checked.
* [Dejager et al. 2002, abstract](https://pubmed.ncbi.nlm.nih.gov/12161529/). Among 22 men the abstract reports 86% with a broader hormonal pattern and 68% with raised T. It does not verify an ASI cutoff or count. We could not inspect the original table. Retrieve its assay, reference sample, time and paired counts before reconstructing the rule. Do not infer the definition from 64% alone.

## H05c | What a unit mismatch would cost

1 mIU/mL of LH equals 1 IU/L. Using the [CDC T conversion](https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/TST_L.htm) of 0.0347 from ng/dL to nmol/L, the multiplier from ng/mL to nmol/L is 3.47. Either scale works if the threshold moves with it.

| Threshold with T in nmol/L | Equivalent with T in ng/mL | Age-calibrated US share above the SI cutoff | Share if the same number is used with T in ng/mL |
|---|---:|---:|---:|
| >120 | >34.58 | 25.58% | 0.75% |
| >138 | >39.77 | 19.68% | 0.31% |
| ≥180 | ≥51.87 | 10.50% | Sparse |
| >200 | >57.64 | 8.27% | Sparse |

The rightmost column is a deliberate mistake. Applying 138 on the mass scale imposes 478.86 on the SI scale. **No evidence links this mistake to a particular study.** The separately identified [Ulm inconsistency](../../hormones/) can have several causes. We predicted under 2% for the unchanged 138 and 5–10% above 200 SI. The 120 SI result was already known. These exploratory estimates use the [same 2,168 US men as H01](../), age target 57.3 ± 10.2 years. [Nominal intervals](sensitivity.csv) account for the survey design. Very small tails are unstable. No estimate is shown for a bin of fewer than ten.

## H05d–f | Whose reference limit?

* **138 SI.** [Querin, Methods ref. 22](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975824/) and the [Italian cognition study, Methods ref. 44](https://pmc.ncbi.nlm.nih.gov/articles/PMC6134140/) both cite [Zuccarello et al.](https://pubmed.ncbi.nlm.nih.gov/17970778/), a functional study of four receptor variants. The abstract does not establish how 138 was derived. The two SBMA papers may overlap. Shared citations add no validation. The expectation of a male infertility source was met, the reference population and assay behind 138 remain unresolved.
* **200 in mass units.** [A 1983 paper](https://pubmed.ncbi.nlm.nih.gov/6411940/) explicitly used the mass product and reported 11.6% over 200 in a subgroup of 86. It attributes the concept to [Aiman et al. 1979](https://pubmed.ncbi.nlm.nih.gov/759869/). The latter abstract describes three men with raised mean T and low androgen binding. Its abstract does not establish that numerical rule. Historical LH calibration is an additional obstacle even after converting T.
* **Evidence against specificity.** [In 1988](https://pubmed.ncbi.nlm.nih.gov/2891722/) a high index was found in several other groups, including 4/28 men with Klinefelter syndrome. [A 2000 study](https://pubmed.ncbi.nlm.nih.gov/10946887/) noted low specificity even though all three mutation carriers had an elevated index. [Padova 2006](https://pubmed.ncbi.nlm.nih.gov/17054461/) described substantial overlap in hormone profiles.
* **180 SI.** [Rocca et al., 8,224 men](https://pubmed.ncbi.nlm.nih.gov/36394509/) gave a threshold of ≥180 for AR variants, ultimately recommending a combination of sperm count and T in their setting. Possible overlap with the earlier Padova series. We predicted sensitivity below 50% and positive predictive value below 15% at 180. **Untested.** The [institutional record](https://hdl.handle.net/11577/3462264) and abstract lacked the 2×2 table and we could not obtain the full paper. This target differs from symptomatic androgen resistance and from an SBMA expansion.

For this section we read the two SBMA methods in full and the cited historical, functional and Padova studies at abstract level. The cutoff comparisons are descriptive.

## H05g | Check directly against another variant series

[MERGE, Methods, Results, Tables 1 and 2, reference 41](https://pmc.ncbi.nlm.nih.gov/articles/PMC12414825/#tbl1) uses **200 SI**, cites Aiman for the biological premise and reports six of 31 men with AR variants above 200. We found a shared conceptual source and no evidence for a shared numerical derivation with the 1983 paper.

We expected missing hormone values. All 31 products were present. The XML's gene column spans 21 AR rows followed by ten blanks. Continuing that label gives a total that agrees with the Results and the summed counts in Table 2. Multiplying the printed components agrees to within 0.05 throughout. Both approaches yield nine above 138, seven at least 180 and six above 200. Infertility selection, heterogeneous variants of varying clinical relevance and possible use of these signs in classification rule out treating those fractions as diagnostic sensitivities. The selected series cannot test H05f.

**Current impact.** H05a–c **5/10**, high confidence in the unit shift and its arithmetic consequences. H05d–e and g **4/10** for evidence synthesis, moderate confidence given missing originals. H05f **2/10**, unresolved. Potential **6/10** if a common protocol, timed serial measurements and local comparators establish that threshold choice changes eligibility or study conclusions. The most efficient immediate check is a reference sheet giving unit-labeled paired counts at each rule. Keep the measured hormones in the analysis.

**Rerun.** Keep the [H01](../) and [T19](../../T19/) files. Run `python3 -B threshold.py` with the same optional CDC directory and `python3 -B mergen.py` with pandas and lxml. The latter reads the public PMC article XML in memory or takes a local copy as its first argument. Only group totals appear in the output.
