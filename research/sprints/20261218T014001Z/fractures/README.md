# Bone density and recorded fractures in the Japanese leuprorelin program

**B08d and B08g · 18 December 2026 UTC · AI-assisted, preliminary research.** Japanese regulatory tables, same JASMITT studies as the [functional](../T11/) and [hormone](../T18/) work. These analyses concern ascertainment and research priorities. No individual treatment inference follows.

**Two 48-week comparisons show similar changes in lumbar density. The fracture comparison is very imprecise.** The blinded trials together had four people with fracture codes on each side. An active-exposure safety pool, which includes longer follow-up, has 33 people with fracture codes. That figure cannot be divided by a placebo rate and interpreted as a treatment effect. Some periods include the same people and exposure lengths differ.

[What the extension adds, how the person counts were bounded, and where to check next](period.md)

## B08d · What is the 6% figure?

The [2025 Japanese bone study](https://pmc.ncbi.nlm.nih.gov/articles/PMC12676183/), Discussion, refers to a decline of about 6%. A [2026 systematic review, abstract inspected](https://pubmed.ncbi.nlm.nih.gov/42992452/) also notes lower BMD. The useful comparison is by arm, measurement site and time. We inspected the Japanese submission [K102, PDF pp. 43–44](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K102_1.pdf#page=44). Its summaries cover average lumbar L2–L4 bone mineral density. The percentages below are reported mean changes relative to baseline.

| Study and visit | Active from start | Placebo at start | Subtracted means, points |
|---|---:|---:|---:|
| 06DB end, reported again as week 48 | −5.51% | −0.18% | −5.33 |
| 11DB week 24 | −2.76% | +0.79% | −3.55 |
| 11DB week 48 | −5.32% | +0.32% | −5.64 |
| 06DB/07OP nominal week 144 | −10.06% | −7.04% | −3.02 |

At week 144 **both sequences received leuprorelin**, for nominally 144 or 96 weeks. The 06DB and 07OP first-year values repeat the same measurements. Subtracting visit means does not reconstruct individual changes or the effect of switching. Exact numbers scanned and SDs of the percentage changes were not established in this summary. A ratio of reported means can differ from a mean of individual ratios. [Numerical check](results/density.csv)

The analytical populations require particular care. [K105 p. 33](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=33) describes a same-machine sensitivity. [K106 p. 20](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=20) restricts 11DB densitometry to same or convertible instruments. The 11DB safety pools below exclude prior treatment, but the density paragraph does not specify an identical inclusion rule. The two density contrasts corroborate the direction. Assuming that every scan came from a unique treatment-naïve participant across trials is unwarranted. Lumbar changes cannot establish the clinical importance of [regional BMD differences](../bone/).

## Three counting rules give three different answers

[The PMDA review, Table 10](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_A100_1.pdf#page=22) covers a broad category. The underlying [K102 p. 36, Tables 2.7.4.2-19 and -20](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K102_1.pdf#page=36) separate fracture terms from osteoporosis. The coding is broader than adjudicated fragility fractures. It includes foot and ankle terms.

| Safety pool | N | Anyone in broad category | People with fracture codes | Fracture-coded events | People coded for osteoporosis |
|---|---:|---:|---:|---:|---:|
| 48-week active | 142 | 6 | 4 | 4 | 2 |
| 48-week placebo | 141 | 5 | 4 | 4 | 1 |
| All active periods | 240 | 36 | 33 | 42 | 7 |
| 11DB treatment-naïve placebo alone | 42 | 2 | 2 | 2 | 0 |

* **48-week randomized comparison.** The treated safety populations of 06DB (100 vs 99) and treatment-naïve 11DB (42 vs 42) each have two fracture codes per arm. Pooled 4/142 vs 4/141 gives sample odds ratio 0.99, conditional exact 95% interval **0.18–5.44**. The counts leave substantial harm and benefit compatible. Five originally assigned in 06DB lie outside its 199 treated safety participants. This analysis is by safety population.
* **All active periods.** The 240 comprise 100 originally treated in 06DB with follow-up where available, 98 from the placebo arm who started active treatment in 07OP, and 42 treatment-naïve active 11DB participants. Category 1 excludes the initial placebo phase and transition events before the delayed group's first active dose. Prior treatment was permitted in 11DB and possible reenrollment motivated exclusion of those participants from the pooled analysis. [K102 pp. 8–12, Tables 2.7.4.1-4 to -6](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K102_1.pdf#page=9) explains both categories and explicitly warns about incomparable durations.
* **Events where a drug relationship could not be excluded.** [K103, Appendix 3, PDF p. 7](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K103_1.pdf#page=7) lists 3 tibia, 2 fibula, 2 foot, and one each ankle, humerus, rib and vertebral compression by affected person within term. This makes **11 person-term memberships and 12 codes** because the ankle row contains two codes. These need not be 11 different people. The [Japanese risk management plan, 15 September 2026, printed p. 4](https://www.pmda.go.jp/RMP/www/400256/9e20baca-b303-4141-8d57-a8a20aae6bac/400256_2499407G3030_016RMP.pdf#page=6) repeats the person-term counts. K102 pp. 7–8 describes the attribution rules. The 30 other fracture codes are not evidence either of causality or safety.

[Every term](results/fracture_terms.csv) · [Attribution comparison](results/related.csv) · [Statistical checks](results/tables.csv)

## B08g · What the category totals reveal and what they cannot establish

**Post hoc at 07:11 UTC.** In the active pool, 33 people with a fracture term plus seven with osteoporosis and a union of 36 implies **four with both**. Therefore 4/7 with an osteoporosis code also had a fracture code, compared with 29/233 without it. In the 48-week pools, neither arm has overlap. An exploratory two-sided Fisher comparison within the active pool gives .0078. The apparent association could arise because a fracture prompts diagnostic assessment, longer observation increases opportunities for both, or high-risk people receive more surveillance. The sequence is unknown. There is no evidence here that a baseline osteoporosis code would have identified those four. Importantly, **29 of 33** fracture reporters have no osteoporosis adverse-event code. This says nothing directly about their DXA results. [Reconstructed overlap](results/overlap.csv)

## Sources and scope

The [original randomized report](https://pubmed.ncbi.nlm.nih.gov/20691641/) and regulatory tables cover the same trial. Constituent event tables were inspected in [06DB, K105 pp. 56–60, Tables 2.7.6.1-22 and -24](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K105_1.pdf#page=60), [11DB, K106 p. 50, Table 2.7.6.2-23](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K106_1.pdf#page=50) and [combined follow-up, K108 p. 1, Table 2.7.6.3-26](https://www.pmda.go.jp/drugs/2017/P20170824001/400256000_22700AMX00128_K108_1.pdf#page=1). Japanese OCR was used for navigation. Numerical cells were read from the page images. Pooled and individual safety reports use different coding versions. The [term-by-term bridge](results/phase_checks.csv) checks event totals, including separate subtraction across the pools. The equality does not establish case-level linkage.

**Predictions.** At 04:15 UTC we expected the roughly 6% number to be within arm, with less confidence in a similar contrast. Both readings were close. At 04:28–04:38 the larger safety tables suggested a later excess, a second calculation route and possible ascertainment issues. The 07:09–07:15 checks verified the core figures. These were prompted by existing results. The review of other clinical papers included abstracts. No claim of priority or absence from paywalled sources is made.

**Impact 6/10 for B08d**, for trialists deciding which safety outcomes to follow past one year. High confidence in the recorded changes and counting distinction, limited precision on randomized fracture risk. **B08g 4/10** for follow-up design, high confidence in the overlap arithmetic and low in temporal interpretation. Request counts by time from baseline and first active dose, incident vs prior osteoporosis, actual scans, injury mechanism and reporting rule. Independent long-term comparison with equivalent surveillance would justify a higher rating.

**Reproduction.** Python 3.10+ and SciPy. Run `python3 -B src/scale.py` from this directory. This also runs [phase.py](src/phase.py) and writes all corresponding tables. [Calculation code](src/scale.py) · [Verified source hashes](sources.tsv)
