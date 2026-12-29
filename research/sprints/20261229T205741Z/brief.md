# Four decisions for the next SBMA study

**29 December 2026 · [Index, sources and reproducibility](README.md)**

## 1. Specify exactly which androgen receptor the assay measures

The short human receptor called AR-A in a [2026 SBMA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13669589/) would contain 730 amino acids on the reference used here. A UniProt entry with the **same alias** is the 388-amino-acid AR45 splice form studied separately in SBMA. A protein search that uses the name alone can combine two different hypotheses.

The transcript issue is less obvious. The [2021 study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8378820/) correctly cites ENST00000396043.2. The .2, .3 and .4 records predict 388, 92 and 612 residues. Every base of the old short RNA also occurs in the two later transcripts and a longer RefSeq RNA. A read in the shared interval cannot identify which 5′ end was used. [Version crosswalk](short/)

In 474 matched public skeletal muscle samples, support for the alternate junction appears in **66 versus 16** samples across two processing releases. At two or more reads this narrows to **20 versus 16**. Outside AR we predicted and found three length-dependent count thresholds compatible with the aligner’s documented defaults. Independent cap data make heart a useful positive comparison. Neither source identifies a protein or an SBMA-specific change. [GTEx check](short/tissues.md) · [How a threshold reverses a comparison](short/read-floors.md) · [Cap data](short/caps.md)

## 2. Separate muscle injury from prediction of disability

Of 2,923 shared assays, 23 passed a joint direction test and the original detection filter. **CSRP3, MYBPC1, MYL3 and TTN** cleared a twofold margin at both sites under the primary model. The four correlate strongly with creatine kinase at UCL (r = .797–.849) and weakly with six-minute walk distance (r = −.103 to +.042). None appeared in the smaller independent panel. A study of progression needs repeated measures and a test of what each marker adds beyond baseline function and CK. [Plasma evidence](plasma/)

Record recent activity and when blood is drawn relative to exertional assessments. Several markers rose during recovery in a separate exercise study. A [row-by-row key](plasma/activity.md) resolves 16,248 half-hour results printed with the same time label as immediate recovery. No SBMA waiting period can be inferred.

## 3. Keep sarcolipin as a readout of residual muscle change

Two mouse experiments left receptor RNA near 8% of each study’s controls on one common scale. Sarcolipin RNA was **1.45×** control after ordinary muscle receptor loss and **18.84×** in older treated mutant mice. Low receptor RNA alone looks insufficient to reproduce the latter response. Age, muscle, genotype, exposure and residual protein all differ. Denervation and Huntington models can show similar extremes. [Mouse comparison](muscle/)

The control choice also affects apparent recovery. In a separate diet study, 83 of 836 selected probes moved more than halfway toward a fixed reference, versus 143 toward same-diet controls. Only 62 passed both definitions. [Diet reanalysis](muscle/diet.md) · [Earlier human muscle comparison](../20261227T035437Z/lines/)

## 4. Lower the priority of UTS2 as a human motor-neuron marker

The UTS2 case–control ratio fell from **2.50× to 1.38×** after selection. Only two of eight lines passed the planned marker check. The smaller difference can reverse under donor omission. The late mouse whole-cord increase is real in the reported measurements, while the human cellular interpretation remains open. A [neonatal source question](neurons/p7.md) affects a separate, small contrast. [Human data](neurons/) · [Mouse data](neurons/mouse.md)

**The next high-value step is an independent review of the receptor measurements and matched clinical blood data.** These findings could prevent ambiguous measurements and make better use of existing samples. They do not establish a disease-modifying treatment, a clinical surrogate or a defensible estimate of time or money saved toward a cure.
