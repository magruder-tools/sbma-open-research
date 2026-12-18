# P46–P49 · Can archived specimens test the high urinary titin result?

**AI-assisted preliminary research. All times below are UTC on 18 December 2026.** [Forecasts, findings and corrections](forecasts.md) · [Study and repository audit](cohorts.md) · [Statistical checks](checks.md) · [Original Japanese titin evidence, P42–45](../titin/README.md)

## Decision

**10:02 UTC update.** [P50, Northern Ireland](northern-ireland.md) gives a specific collection plan and confirms five banked SBMA serum samples in a published study. The matching urine count remains unknown.

First establish how many men with genetically confirmed spinal and bulbar muscular atrophy (SBMA) have **same-visit urine, blood and functional outcomes**, with permission for the intended research. This is the main uncertainty. I found historical Japanese frozen specimens and a separate US clinical study that specifies both specimen types. I did not verify current usable SBMA aliquots in either. For amyotrophic lateral sclerosis (ALS), a US-led cohort already measured both serum creatinine and a urinary marker divided by urine creatinine at baseline. Its public inventory supports checking availability of an independent ALS comparator group.

**The strongest near-term test uses the full specimen frame.** Start from all eligible baseline urine donors, including those omitted from earlier normalized-marker analyses. At a minimum, the aggregate availability table needs diagnosis, sex, visit, age and disease duration bands, collection site and year, processing and storage conditions, matched blood, functional outcomes, relevant consent and sufficient remaining volume. Separately count no specimen, failed assay, low and high urine creatinine, and other exclusions. Existing public summaries cannot supply this table. No repository was contacted and no access was requested.

For a new blinded comparison, use the same assay, handling and timing in both diagnoses, with each diagnosis represented within collection sites and assay batches. An archival Japanese SBMA group versus a US ALS group would confound diagnosis with site, time and processing. A newly collected, harmonized SBMA/ALS comparison would be preferable if overlap cannot be resolved. Pair predeclared raw and normalized urinary N-terminal titin with urinary creatinine, a dilution measure such as osmolality, serum creatinine, cystatin C, lean mass, functional score and disease stage. Report indeterminate results and performance among everyone sampled. Prespecify diagnosis, assay orientation, concentration threshold and missing-data rules independently of validation outcomes. The [Japanese ROC grid](../titin/results/area.csv) contains ranks only.

| ID | Relevant evidence | Decision today | Impact and confidence |
|---|---|---|---|
| P46 | NIH pairs planned. Nagoya CRECKET reports laboratory measurements of serum and urine creatinine, with DXA lean mass scheduled. | Prioritize a specimen and missingness inventory, and a separate analysis of the randomized denominator challenge. | 4/10. High on sources, low on reuse. Potential 6 if recent usable pairs exist. |
| P47A–C | Residual serum and urine frozen in the older Japanese project. Its proposed bank had not been established. Related urine 8-OHdG numbers are already creatinine-normalized. | Check residual availability and cohort overlap before treating these reports as replication. | 4/10 on archiving, 2/10 for the summary-statistic caveat. High confidence in the source text. |
| P48 | Genotype calls and chemistry exist at UK Biobank. Carrier-level overlap and clinical disease status remain unknown. | Consider a separate population analysis of urinary creatinine, conditional on verified expansion calls. | 3/10. Moderate confidence on feasibility, low on actual overlap. |
| P49A–B | Sheffield measured raw and normalized urinary p75ECD. Its within-person interpretation depends on the denominator. | Keep several dilution analyses and provide exact denominators by endpoint. | 4/10 for design, 2/10 for arithmetic caveats. Evidence in ALS only. |
| P49C–E | An independent ALS inventory and a published baseline combination of serum and urine markers. | Prioritize the CReATe inventory over projecting availability from a trial enrollment total. | 5/10. High confidence on published outputs, moderate on the conditional male count, low on remaining volumes. Potential 6 with comparable specimens. |
| P49F–G | Small selected comparison groups leave high-specificity performance uncertain. | Plan for errors, attrition and power. Retain specimens across the creatinine range. | 5/10. High confidence conditional on the grid and design assumptions. |

## P49C–E · A real ALS comparator, with an important limit

**04:25–04:28.** [CReATe PGB1, Tables 1 and 2, Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11415817/) and [online appendix mmc2.docx, eTables 1 and 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC11415817.1/mmc2.docx) were inspected. Among 203 trial-eligible ALS participants, including 112 men, baseline measurements included 203 serum creatinine, serum NfL and pNfH results, 201 plasma miRNA profiles and **160 urinary p75ECD/creatinine results**. This implies 160 people with both serum and urine results in the baseline analysis and at least 158 with all three specimen types under the common baseline population. The study reports blood and urine collection at visits. Timing within a visit, assay availability now and older residual aliquots are separate questions.

The study excluded ALS with frontotemporal dementia, required less than 3 years since weakness onset and erect slow vital capacity of at least 50% predicted. It rejected urine samples with creatinine below 0.3 ± 0.03 or above 3.0 ± 0.3 mg/mL, as printed. **The reason for the 43 missing urinary endpoints was not broken down.** Do not assign all 43 to this rule. No urinary titin result is established here.

The overall mean ± SD of p75ECD was 5.54 ± 2.42 ng/mg urinary creatinine. It was 5.34 ± 2.57 in women and 5.68 ± 2.31 in men. The integer number of male observations permitted by these six rounded moments is **90–98**, assuming an unweighted, common 160-person baseline panel and nearest-cent rounding. The means imply the same result alone. The sample-SD identity is compatible with all 14 separately known serum group margins. Doubling the rounding radius admits 85–103 men. The published upper range also appears as 16.1 in Table 2, 16.2 in eTable 1 and 16.15 in eTable 2, which warrants caution about reporting precision. These bounds do not count usable archived samples. See [method and failure tests](checks.md#p49e--what-can-the-marginal-summaries-identify).

The [August 2025 CReATe inventory](https://create.rarediseasesnetwork.org/sites/default/files/CReATe_Biorepository_Summary_Aug_2025.jpg) shows 837 ALS including ALS-FTD participants contributing urine at visit 1 and 847 contributing serum. It covers three protocols, including PGB1. Do not add the 160 to 837. The image gives marginal visit counts. Its conditional overlap calculations and uncertainties are [documented separately](checks.md#p49c-and-p49d--inventory-overlap).

## P49F–G · What the available numbers can test

**04:28–04:30.** For a single fixed cutoff tested on independent ALS controls, these are minimum evaluable controls to put a one-sided lower bound on specificity at or above 95%. The second column family uses the same eight-limit adjustment as [P45](../titin/README.md).

| False positives observed | One 95% lower bound | One bound in a family of eight |
|---:|---:|---:|
| 0 | 59 | 99 |
| 1 | 93 | 141 |
| 2 | 124 | 177 |
| 3 | 153 | 210 |

A male sample of 90–98 straddles the **one-error** minimum of 93. The apparent shortfall from 99 controls is sensitive to rounding. Neither minimum guarantees power. At an assumed, unobserved 99% true specificity the first n with ≥80% power for the single bound is 124. For the adjusted bound the first is 210, and n = 242 is the first after which the power stays at least 80% through 5,000 evaluable controls. This is power for the specificity component alone. Even if a study has a 90% chance to obtain those sample counts, the unconditional success probability can be lower.

Using the P43 rank grid as a stress test, suppose previously uncounted ALS comparators would all score above every retained SBMA score. Maximum sensitivity at ≥95% empirical specificity would change from 60/69 to 56/69, 47/69 or 0/69 with one, two or three such observations. Three extra comparators still leave a budget of only two false positives. This extreme ordering tests vulnerability to selective loss. **There is no evidence that any such exclusions occurred in the Japanese study.** See [full sensitivity analysis](checks.md#p49f-and-p49g--errors-yield-and-selection).

## Reproduce

Run from this directory with Python 3.12, NumPy and SciPy. These calculations require no external access or participant data.

```sh
python moments.py
python design.py
python checks.py
```

[Inputs](moment_inputs.csv) transcribe the public group moments with trailing zeros retained. The [registry screen](registry_screen.csv) records study IDs, enrollment labels, dates, trial-level flags and source links. Other inputs are small aggregates in the scripts and cited next to the calculations in [checks.md](checks.md). The scripts regenerate the result CSVs. No scripts access live registries. External records can change after this review. This is a targeted search, with no exhaustive claim. No paper, participant-level data or proprietary instrument is included.
