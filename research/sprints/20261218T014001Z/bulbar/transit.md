# W01b and W04 | Throat, airway and esophagus in one small series

AI-assisted, preliminary · 18 December 2026 UTC · human observations · no treatment inference

**What a swallowing study can miss.** In a selected Japanese series, five people with SBMA had no recorded airway entry on the examination. Three of those five still had appreciable residue farther down the esophagus after a thickened liquid. The imaging field and the test food matter.

## W01b | A different part of the swallow

**Observation and calculation, 02:04:30 UTC.** [Yaguchi et al., 2026, Table 4 and Evaluation of the VFSS](https://pmc.ncbi.nlm.nih.gov/articles/PMC13855167/#t004) describe eight people with a videofluoroscopic swallowing study (VFSS) from a series of 12 who had chest CT. All eight had pharyngeal dysphagia. Six had moderate or severe esophageal residue and four had severe residue. Cross-tabulating the reported penetration–aspiration scale (PAS) and esophageal grades gives the following counts.

| Among those with PAS 1 on the examination | Count | Illustrative Wilson 95% interval |
|---|---:|---:|
| Moderate or severe esophageal residue, grades 2–3 | 3/5 | 23–88% |
| Severe residue, grade 3 | 2/5 | 12–77% |

The paper reports the marginal counts. The joint calculation adds a distinction between airway entry and transit. It was developed after reading the totals. The first result was already at least 3/5 by arithmetic. Before matching rows, the expectation was that 2 or 3 of the 5 would have severe residue. The two outcomes were measured within an examination, with **no assurance they refer to the same bolus**. No quantitative first-swallow pharyngeal score is supplied. This does not show that pharyngeal clearance was normal.

Study participants were selected for chest CT at a Japanese hospital in 2014–25. The authors excluded certain causes of dilation, nasogastric tubes and positive pressure ventilation. I found no criterion for selecting the eight for VFSS. The study used upright jelly, thickened and thin liquids. Pharyngeal residue and PAS were assessed laterally, esophageal residue in the front-to-back view after thickened liquid. The protocol does not specify a bolus volume, exact scoring frame or VFSS blinding. Selection can easily dominate the intervals. The rates cannot be generalized to all people with SBMA.

**Decision.** Trial teams studying eating burden can retain separate airway and esophageal readings in existing clinically acquired studies. A normal airway score alone cannot settle transit in this series. No case is made for additional radiation, treatment, or pneumonia prediction. Current impact **4/10**. Confidence is high in the count, very low in generalizability. Potential **6/10** if a consecutive sample links delayed clearance on matched boluses to meal time or food avoidance after accounting for pharyngeal impairment.

## W04 | Can the CT measurement distinguish severe residue within SBMA?

**Forecast, 02:05:02 UTC.** [Tables 2 and 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC13855167/#t002) compare 12 people with SBMA to 45 men with ischemic stroke. Middle thoracic diameter showed a clear between-group contrast with little reported age association. Upper diameter differed too, but a 10 mm cutoff was exceeded by all 12 with SBMA. The lower segment looked less informative. Before examining linked diameters, I expected middle diameter to order at least 75% of severe versus milder pairs correctly, with positive rank correlation across all grades. I also expected positive ordering in the upper segment and weaker ordering in the lower. This was a within-paper test after seeing group results, without an independent cohort.

**Result, 02:05:47 UTC.** The middle measurement missed the forecast. For each of the four with grade 3, compare the maximum air-column diameter to each of the other four. AUC is the fraction of the 16 comparisons in the predicted order, with half credit for ties. Eight people contributed, not 16 independent observations.

| CT segment or comparator | AUC | Range after omitting one person | Spearman correlation with grade | Exact two-sided P | Three-region P |
|---|---:|---:|---:|---:|---:|
| Middle, forecast | 0.688 | 0.583–0.917 | 0.180 | 34/70 | 52/70 |
| Upper | 0.813 | 0.750–1.000 | 0.437 | 14/70 | 34/70 |
| Lower | 0.438 | 0.250–0.583 | −0.129 | 62/70 | 70/70 |
| Age, years | 0.656 | 0.542–0.792 | 0.246 | 36/70 | — |

The upper result is interesting only after selection. All 70 allocations of four severe labels were enumerated. The last column compares each absolute AUC departure from 0.5 with the maximum across the three CT regions under each common permutation. These are descriptive checks under exchangeability, which age, disease severity and selection could compromise. The deletion ranges are sensitivity checks, not confidence intervals. The same dataset supports W01b and W04. The CT was supine at end inspiration, measuring air rather than transit. Study dates for CT and VFSS cannot be assumed to coincide. Distention from swallowed air, age or referral may explain ordering.

**Decision.** Keep CT caliber and functional transit separate. A future independent study using existing clinically indicated images should retain continuous regional values and record CT–VFSS interval, patient-reported eating burden and age. Require a prespecified gain over age and pharyngeal measures on held-out patients before considering a prediction rule. Current impact **3/10**, potential **6/10** if replicated. Confidence is high for the calculation and very low for transport to a new series. The observed upper rank does not justify choosing a clinical cutoff.

## Reproduction

I inspected the public full text, including the primary study methods and aggregate results. A script read the corresponding published fields in Table 4. No participant data are included here. [Run transit.py](transit.py) using Python 3.10 or newer. It reads the [versioned XML](https://pmc-oa-opendata.s3.amazonaws.com/PMC13855167.1/PMC13855167.1.xml?md5=f0d383f3696df682da5322a510ebd86c) in memory, checks its SHA-256 hash, computes aggregate statistics, and verifies the AUC using an independent rank-sum identity. An optional argument gives a local copy of the same source XML.

```sh
python3 transit.py
```

[Expected aggregate output](transit-results.txt) · [Original publication](https://doi.org/10.2169/internalmedicine.7004-25), pp. 2975–80.
