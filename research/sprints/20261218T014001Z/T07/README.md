# Four questions about walking assessments in SBMA

AI-assisted exploratory reanalysis, 18 December 2026 UTC. All four checks use the same [Doreswamy et al. paper](https://doi.org/10.1371/journal.pdig.0001416) and [S1 workbook](https://doi.org/10.1371/journal.pdig.0001416.s001). Of 15 people enrolled, 10 completed the visits, and nine had measured distance at all three visits. Each analysis uses the available data specified below. The checks share participants and measurement errors.

| Finding | What changes |
|---|---|
| [T12 · Stance and double support](T12.md) | One internally inconsistent assessment changes a fitted slope from about −2 to −42 metres per percentage point. The stronger association largely reflects the same walk. |
| [T13 · Analysis sets and labels](T13.md) | A published eight-score summary can be reproduced within ten available scores. The difference between visit means overstates the decline among the matched eight. |
| [T15 · A possible lead for follow-up](T15.md) | A baseline stance calculation beat carrying forward distance at 12 months but failed at six months. The test using separate visits is inconclusive. |
| [T07 · Cadence and stride](#t07--how-much-of-walking-distance-can-two-sensor-measures-recover) | The two metrics together track the measured distance closely. A trial should report their agreement and differences. |

[Methods and exact source locations](METHODS.md) · [Aggregate results](results.txt) · [Second numerical check](verification.txt) · [Rerun](reproduce.py)

## T07 · How much of walking distance can two sensor measures recover?

**Forecast at 01:56:16 UTC.** The [ROMA-KD record](https://clinicaltrials.gov/study/NCT07968662#outcome-measures), updated 2 December 2026, lists change in total SBMAFRS as its 52-week primary outcome. Secondary outcomes 1, 4 and 5 measure distance, digital cadence and stride length during the same six-minute walk. The question is how much independent information to expect from these three results. This is a separate cohort. No assumption about device equivalence or trial outcomes is needed.

If C is mean cadence in steps/minute and L mean stride length in metres, a six-minute projection is **P = 3CL**. Two steps make one stride. Pauses, turns, how averages are computed, and sensor errors can all separate this projection from a measuring wheel. In [S1](https://doi.org/10.1371/journal.pdig.0001416.s001), compare columns M, AE and AF.

- Across 27 matched visits, P was within 10% of the wheel on **26** and lower on **24**. Mean signed discrepancy was −20.37 m. Averaging first within each of ten participants gave −20.04 m, approximate 95% t interval −32.30 to −7.77. The estimate ranged from −22.18 to −17.10 with any one participant omitted.
- The earlier expectation of worse agreement with walking aids failed. Mean absolute discrepancy averaged by person was 9.51 m with an aid versus 33.83 m without, five people per group. Speed, distance and disease severity can confound this difference.
- Combining left and right products separately changed P by an average absolute 0.001 m. Multiplying reported mean gait speed by 360 seconds differed from P by 0.92 m on average in absolute terms. These choices do little to explain the wheel discrepancy.
- **Longitudinal agreement was stronger than expected.** In nine annual pairs, measured change averaged −15.22 m and projected change −11.34 m. All nine directions agreed, Pearson r = 0.966. The mean absolute difference in changes was 14.77 m, approximate 95% t interval 6.29 to 23.25. Calibrating by each person's initial wheel-to-projection ratio reduced this to 12.99 m.

The exact change in P can be split into 1.5 × ΔC × (L₀ + L₁) and 1.5 × ΔL × (C₀ + C₁). In the matched nine, these terms averaged +0.73 and −12.07 m respectively. Both t intervals spanned zero. The two terms opposed each other in two pairs, with at least half their combined absolute magnitude cancelling in one. This is an arithmetic breakdown and cannot identify the cause of slower walking.

**Decision and confidence.** Trial analysts can prespecify a comparison of wheel distance with 3CL, describe turns and inactive periods, and examine the two change components when results diverge. Counting three concordant effects as three independent confirmations would overstate the evidence. Impact today **4/10**, potential **6/10** if transport and incremental value are demonstrated using the actual trial protocol. Confidence is high in the workbook calculations and low in the size of any future trial discrepancy.
