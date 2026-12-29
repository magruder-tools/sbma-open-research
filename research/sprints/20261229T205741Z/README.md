# SBMA Open Research · 29 December 2026

**Start with the [two-minute brief](brief.md).** These are exploratory, AI-assisted secondary analyses of public research on spinal and bulbar muscular atrophy (SBMA, Kennedy’s disease). They address study design and interpretation. There is no new clinical intervention or patient-level treatment result.

## Find a result or check the evidence

| For a researcher asking | Read first | Data and verification |
|---|---|---|
| Which short androgen receptor is this? | [AR-A, AR45 and the transcript-version problem](short/) · [Protein matches](short/protein.md) | [Transcript versions](short/results/releases.csv) · [Exact containment](short/results/containment.csv) |
| Can a missing junction be a software effect? | [474 matched muscle samples](short/tissues.md) · [A reversal under different reporting rules](short/read-floors.md) · [RNA-start atlas](short/caps.md) | [Matched results](short/results/matched.csv) · [Count thresholds](short/results/floor_totals.csv) · [Methods](short/methods.md) |
| Which plasma measurements merit another look? | [Two-site evidence](plasma/) · [Korean panel](plasma/korea.md) | [40-marker table](plasma/results/panel.csv) · [Column guide](plasma/columns.md) · [Methods](plasma/methods.md) |
| Can visit timing affect a marker? | [Exercise and 16,248 ambiguous half-hour labels](plasma/activity.md) | [Generate the hour key](plasma/time_key.py) · [Per-marker results](plasma/results/activity.csv) |
| Is sarcolipin high simply because receptor RNA is low? | [Knockout and treated mice](muscle/) · [Diet, controls and survival](muscle/diet.md) | [Matched-scale RNA](muscle/results/matched.csv) · [Rank sensitivity](muscle/results/rank_filters.csv) · [Methods](muscle/methods.md) |
| Does the urotensin signal survive cell selection? | [Human lines](neurons/) · [Mouse age and tissue](neurons/mouse.md) · [Fig. 8d question](neurons/p7.md) | [Human results](neurons/results/human_summary.csv) · [Methods](neurons/methods.md) |

## What changed since the last run

The [previous brief](../20261227T035437Z/brief.md) left muscle and motor-neuron predictions open. The ordinary receptor loss prediction held in its specified model. The human UTS2 enrichment prediction failed its control and the case–control gap shrank. The acute receptor overexpression comparison was uninformative because the raw probe failed. The plasma, receptor and timing checks extend the original questions. [Initial notes](questions.md) and the linked dated plans preserve the order of analysis. These are informal forecasts. Findings chosen after viewing data are exploratory.

## Reproducibility and continuity

* From this directory run `python3 check_brief.py` to check selected headline calculations against the saved tables using the standard library. The [replay guide](replay.md) covers recomputation and independent review. Source manifests link the archived public inputs. Original large files and sample metadata are excluded.
* [Priority questions for data owners](questions-for-review.md) · [Earlier 27–28 December work](../20261227T035437Z/) · [18 December work](../20261218T014001Z/) · [Research library and corrections](../../README.md) · [Repository](../../../README.md)

All work in this directory is dated. No external review is implied. A public source issue can reflect different versions or explanatory metadata. Check the original identifiers and source notes before using a numerical result.
