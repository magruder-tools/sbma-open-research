# T03 · Which scale and sign did PIONEER-KD use?

**18 December 2026 UTC · AI-assisted, preliminary · Registry definition conflict.** The posted modified SBMA functional rating scale description lists a maximum of **30**. Its stated item-sum rule gives **24**. The published means and SDs are compatible with ordinary integer points. A simple proportional rescaling from 24 to 30 fails in five of six rows. This establishes a problem with the description. It does not establish a calculation error in the trial.

## What the sources say

* [ClinicalTrials.gov, NCT06411912](https://clinicaltrials.gov/study/NCT06411912?tab=results), outcome 4, describes a sum of trunk and lower-limb items, rated from 0 worst to 4 normal, then states a 0–30 range. The same wording is present in the [public structured record](https://clinicaltrials.gov/api/v2/studies/NCT06411912), first secondary outcome and fourth posted results measure. These are two fields for the same study.
* [Hashizume et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC5608513/), §3.1 and Table 1, enumerate **four trunk and two lower-limb items**. The full scale includes 14 items, maximum 56. [Huggett et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11666247/), Methods and Figure 3C, derive the modified scale using those two domains. Six items scored 0–4 sum to 0–24. Even without the item count, 30 is not divisible by 4.
* [PIONEER protocol v11](https://cdn.clinicaltrials.gov/large-docs/12/NCT06411912/Prot_SAP_000.pdf#page=42), §6.2.13, describes the parent scale as higher better. The [EU report](https://euclinicaltrials.eu/ctis-public-api/documents/2023-507128-22-00/3b0a2ccf-1e06-4f07-a14b-5220e08fee64/download), pp. 5, 8 and Table 7, describes the baseline-adjusted repeated-measures model, lack of power and multiplicity adjustment for secondary endpoints, and elevation of the modified scale to a secondary endpoint based on global SBMA data.
* [Zanovello et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC13427789/), Table 1 and text introducing Figure 1, report an observed 15–24 range and explicitly code negative changes as worsening. That is an example of a scoring convention. It cannot independently verify the trial's implementation.

## What can be recovered from the numbers?

| Visit | Placebo, mean (SD), n | NIDO-361, mean (SD), n |
|---|---:|---:|
| Baseline | 15.9 (2.83), 26 | 15.2 (2.00), 28 |
| Day 180 | +0.7 (1.69), 26 | +0.5 (1.26), 28 |
| Day 360 | +1.2 (1.88), 26 | +0.1 (2.01), 27 |

The outcome title says “Change From Baseline.” Follow-up class labels say “Scores.” The day 360 NIDO-361 row **cannot be a sample of nonnegative absolute scores** under the posted mean and sample SD convention. For n nonnegative values, the sum of squares is at most the square of the sum, so SD ≤ √n × mean. Even taking the top of the rounding interval for the mean, √27 × 0.15 = 0.779, far below an SD of 2.01. The same argument rules out unsigned absolute changes in that row. This supports interpreting the follow-up numbers as signed changes.

**The sign convention remains an assumption.** Under ordinary follow-up minus baseline scoring, the day 360 placebo mean represents an improvement. Its direction differs from the deterioration discussed in the global paper, which describes a 0.9-point annual change in magnitude. Cohort selection, variation, learning, case mix or score handling could contribute. A disagreement with natural history is insufficient reason to reverse the sign. The EU summary does not supply a second numerical arm-by-visit table for verification. Do not treat a difference of these two printed changes as the published adjusted treatment contrast.

The arithmetic also checks whether someone might have stretched a 24-point scale to 30 points. For each arm and visit I searched for integer sums and sums of squares reproducing both displayed moments, allowing normal rounding to the shown digits. All six combinations work with integer units. Only the NIDO-361 baseline works under an exact multiplier of 30/24 = 1.25 before summarizing. This check assumes ordinary sample means and SDs. It cannot exclude different items, a constant offset, interpolation, adjusted means or a transformation followed by rounding at the person level.

Under integer scoring, all six rows even admit baseline scores restricted to 4–20 and signed changes restricted to −4 to +4. Consequently adding **or** subtracting those changes can yield valid scores under the two subtraction conventions. No individual links are needed for this feasibility argument. For placebo at day 360, between **8 and 25 of 26** values can be positive given the aggregate moments and integer support. The lower bound follows already from the possible (sum, sum of squares) pairs (31,125) or (32,128). The number positive must be at least the squared sum divided by the sum of squares. This range is conditional, and a positive value alone does not define a clinically meaningful response.

**Decision.** Use the conventional 0–24 item definition when describing the published six-item instrument. Annotate the trial's conflicting 0–30 field, keep the posted values verbatim and label any assumed change direction. A one-page scoring specification and a table of absolute baseline and follow-up means for the same people, paired change and model estimate would settle the question. **Impact 5/10** for cross-trial extraction and natural-history comparisons. High confidence in the item-count conflict and arithmetic. Low confidence about undocumented scoring details. **Potential 6/10** if independent clarification changes a commonly used historical comparison.

## Rerun and timing

Run `python3 reproduce.py` with Python 3.10+, NumPy and SciPy with mixed-integer optimization. Add `--online` to check the posted values and visit denominators. [Source values](printed.csv) and [tests](tests.csv) are aggregate only. For candidate integer sums S and sums of squares Q, require Q−S even and both unit × S/n and unit × √[(Q−S²/n)/(n−1)] inside their rounding bins. Verify feasibility over integer counts by score category and bound the total positive count by minimization and maximization. The general support is 0–24 at baseline and −24 to +24 on follow-up.

On 18 December UTC the range check was recorded at 01:46:27 and the conflict identified at 01:47:46. After seeing the integer fit, I predicted at 02:38:54 that a proportional 0–30 rescaling would fail at least one row. This held by 02:39:21. The nonnegative-score bound and positive-count analysis are post hoc. The independent source and feasibility rerun completed at 02:40:17. All linked records were inspected. No separate arm-by-visit publication was located by a targeted Europe PMC search for PIONEER-KD, NCT06411912 or NIDO-361.
