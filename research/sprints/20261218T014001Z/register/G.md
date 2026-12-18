# Repeat counts, carrier estimates and mosaicism

**AI-assisted · Preliminary · Reassessed 2026-12-18 21:47 UTC** · [Score guide and all sections](README.md)

Each row gives the time of the first public save of the primary evidence file (UTC). Later additions share its link. If the file is new, the reassessment time applies. The date within each report and the [commit history](../chronology.md) distinguish early expectations from later checks.


| Finding IDs and evidence | Current / potential | Status and confidence | Research decision | Strongest concern and next check |
|---|---|---|---|---|
| G01 G02 G03 G04 <br>2026-12-18 02:26 · [1](../biobank/README.md) | **5 / 7** | Discrepancy. High on published counts | Reconcile male and female AR tails before estimating prevalence from biobanks. | Another repeat locus has a similar pattern. Check callability, filters and denominators by sex. |
| G05 G06 <br>2026-12-18 02:26 · [1](../biobank/caller.md) | **4 / 6** | Mechanism candidate. High for software behavior | Check the repeat-calling operator before interpreting extreme scores. | The tested operation may differ in production. Obtain the actual build and options. |
| G07 G08 <br>2026-12-18 02:48 · [1](../biobank/quality/README.md) | **4 / 6** | Simulation. High on synthetic inputs | Retain quality fields when testing candidate selection. | Constructed inputs cannot show how often this happens. Verify on blinded calls. |
| G09 G10 <br>2026-12-18 03:22 · [1](../biobank/addon/README.md) [2](../biobank/addon/depth.md) | **5 / 7** | Revised. High on stated limits | Distinguish observations from lower bounds when comparing populations. | The simple depth explanation failed. Align the repeat definition and denominator. |
| G11 <br>2026-12-18 03:18 · [1](../biobank/provenance/README.md) | **5 / –** | Provenance. High for table arithmetic | Keep the reproducible male genome rows separate from inconsistent comparisons. | Overlap can masquerade as replication. Recover exact inclusion lists. |
| G11a G11b <br>2026-12-18 08:09 · [1](../diagnoses/README.md) | **5 / 7** | Selection. High for eligibility constraints | Account for diagnostic eligibility in case-control code comparisons. | Entry can force associations upward. Compare on a shared independent entry rule. |
| G11c G11d G11e G11f <br>2026-12-18 08:16 · [1](../diagnoses/burden.md) [2](../diagnoses/dependence.md) | **5 / 7** | Bound. High for nonidentifiability | Request joint diagnostic counts and observation time. | Different dependence and follow-up patterns fit similar marginal totals. Refit under one ascertainment window. |
| G12 <br>2026-12-18 03:45 · [1](../biobank/support/README.md) | **4 / –** | Counterexample. High in synthetic checks | Read the support fields before accepting an INREPEAT label. | The label alone cannot establish a supported expansion. Verify orthogonally. |
| G13 G14 <br>2026-12-18 03:55 · [1](../biobank/selection.md) [2](../biobank/age/README.md) | **4 / 6** | Sensitivity. Moderate for transport | Distinguish age eligibility from penetrance when comparing case yield. | Age structure may differ. Obtain sex-specific follow-up and repeat counts. |
| G15 G16 <br>2026-12-18 03:55 · [1](../biobank/claims/README.md) [2](../biobank/latvia/README.md) | **4 / 6** | Clarification. Moderate for ascertainment | Define new cases and population denominators separately in national estimates. | Returns and new entries are confounded by annual totals. Recover first observation and prior washout. |
| G17 G18 <br>2026-12-18 05:50 · [1](../biobank/mosaic/README.md) [2](../biobank/mosaic/tissue.md) | **4 / 6** | Qualified. Limited by tissue comparison | Avoid transferring blood mosaicism directly to muscle. | CAG length and duration differ. Compare paired tissues and measures in the same people. |
| G19 G19a G19b G19c G19d G19e <br>2026-12-18 06:00 · [1](../biobank/mosaic/figure4/README.md) | **5 / 7** | Bound. High conditional on figure readings | Retain uncertainty about age effects after repeat adjustment. | Marginal age associations can hide adjusted effects. Recover tissue-level joint summaries and reconcile the skin frequency. |
