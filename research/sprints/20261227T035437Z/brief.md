# Which findings would change an SBMA study?

**Session closed 28 December 2026 UTC · [Index and reproducibility](README.md)**

The strongest immediate result concerns study design. A change toward a healthy reference can also occur in healthy cells exposed to the same drug. In the next muscle study, keep both untreated and exposed controls, show all four group means, and report the response of each independent line.

## 1. A different control changes the answer

In [human induced muscle cultures exposed to ARD-1676](lines/), 62 of 72 selected RNA rows closed at least half their starting gap on a log₂ scale when compared with control cells on vehicle. With both groups on drug, **35 of 72** passed. Of those, 32 also passed the first comparison. The right-hand colors in the published heatmap track the change in affected cells much more closely than the remaining gap. The original plotting matrix could settle that interpretation.

[One example from the same data](reversal/holdout.md) illustrates the distinction. Before exposure, the ratio of sarcolipin RNA to ATP2A1 pump RNA was 4.39 times the control ratio. After exposure, the ratio in affected cells was **1.06 times the untreated reference and 2.63 times the exposed reference**. These are different questions. Affected and control cells both responded.

**Limit.** There were only two affected and two control lines, each with three libraries per condition. The results are sensitive to lines and calculations. The 72 rows were selected for large changes. This analysis does not estimate the fraction of all genes restored, patient benefit or a list of validated targets.

## 2. Keep sarcolipin as a measurement candidate

In [52-week mouse muscle after an AR-targeted antisense intervention](reversal/), fitted transcript changes closed roughly 75% of the Atp2a1 gap and 14% of the Sln gap on the log₂ scale. A related imbalance appeared in [older mice and injured muscle](reversal/holdout.md). A [Huntington disease mouse model](reversal/external.md) reproduced even the three-ratio pattern. This weakens claims of SBMA specificity. Models disagree on the consequences of lowering sarcolipin. The useful follow-up is a paired comparison of both pump proteins, sarcolipin, calcium handling and muscle function.

## 3. Clinical charts constrain what can be claimed

The [AJ201 sponsor charts](biopsy/) show a thresholded reduction of mutant receptor in nuclear-enriched material for 9/17 treated and 1/6 placebo participants with that measurement. The sponsor reports no significant group difference for total mutant receptor. Under the same-roster assumption, **2 to 9 of the 9** treated participants meeting the nuclear threshold could have had stable or better function on SBMAFRS. Among all 17 treated participants, 4–7 must have had favorable creatine kinase results alongside worse SBMAFRS. The overlap bounds follow from counts. Patient-level association and treatment efficacy remain undetermined.

In a [separate 87-person nerve study](nerve/), adding age at diagnosis to symptom duration reduced estimated sensory differences between repeat-length groups by 37–48%. The forecast that two differences would shrink by at least half failed. Record actual examination age in a replication.

## 4. Two findings need source clarification

* [Short androgen receptor](short/). On the plotted three-month spinal cord scales, the short-to-long ratio was about 3.36 times higher in knock-in males, while the short-band signal was 0.64 times the control value. Common calibration is uncertain. Three visible points fit four knock-in summaries better than four observations under the stated mean and standard error convention. Ask for counts by tissue and the original intensities. Band size alone cannot distinguish downstream translation from cleavage.
* [Mouse samples](lineage/). Only three comparable sites in two genes passed the primary coverage filter. The identity of a particular outside cell line remains unproven. Retain the provenance question without assigning a source.

## Handoff

The [motor-neuron enrichment plan](peptides/plan.md) is the most useful unfinished question. Check whether the proposed UTS2 difference persists after enrichment, giving the two clones from one control donor a single vote. The [ordinary receptor activity comparisons](reversal/ar-plan.md) are also pending. Neither is a result.

These findings may help choose controls and avoid ambiguous measurements. There is no observed counterfactual for development time or spending and no defensible estimate of years or dollars saved toward a cure.
