# A developmental splice form separates a muscle response from a pump claim

**P65b,c,f · 18 December 2026, 20:14–20:46 UTC · Preliminary AI-assisted reanalysis**  
[SBMA test and earlier null](sbma.md) · [Why 72 hours is insufficient](channel.md) · [Mouse series and source files](../../ligand/segments/atlas.md) · [Injury comparisons](../../muscle/M09bc-methods.md) · [The human SLN question](../README.md)

A muscle lab can ask two questions of the same calcium pump. How much *Atp2a1* RNA is present? How much uses the developmental ending? After a nerve is cut, **total gene coverage and the developmental junction move in opposite directions**. In that setting, the splice signal also changes with two interventions affecting histone deacetylases (HDACs). A treatment-associated shift of this RNA toward adult controls in SBMA could reflect an altered muscle response even without restoration of motor input.

![Exon 22 skip percentage falls with normal development, rises after surgical denervation, and is lower with two HDAC interventions after denervation](development.svg)

## What is counted

Mouse *Atp2a1* is on the minus strand. Including exon 22 at chr7 126446545–126446586 in mm10 gives the SERCA1a ending. Skipping the 42 bases changes the stop and replaces the terminal glycine with eight residues. We translated the paths against [Q8R429](https://www.uniprot.org/uniprotkb/Q8R429/entry) and checked the [published distinction](https://pubmed.ncbi.nlm.nih.gov/25515082/) in the review abstract. We also checked the two *Atp2a2* paths against [O55143](https://www.uniprot.org/uniprotkb/O55143/entry), alternative sequence VSP_000359.

* **Long reads.** Among transcript assignments with the skip or with **both** inclusion junctions, report the percent skipped. Count partial assignments independently. This uses deposited structures, subject to [alignment errors](../../ligand/segments/atlas.md). We have not validated every molecule.
* **Short reads.** Divide skips by skips plus the arithmetic mean of the two flanking inclusion counts, separately per sample. The exact minus-strand recount3 introns are 126446127–126446870 for skip, 126446127–126446544 and 126446587–126446870 for inclusion, one-based closed. Detection can differ between junctions. Repeat with either inclusion junction alone and with endpoints within 10 bases. These are RNA readouts. Neither method measures the fraction of pumps with each ending.

## P65b · Predicted developmental control

In the [28 mouse libraries](../../ligand/segments/atlas_sources.csv), day 4 gave 102,944 skip assignments among 126,201 resolved (81.57%). The four library values were 78.02–84.35%. The pooled fraction fell to 21.93% by day 10 and 4.31% by day 14. At two months it was .111% (.096–.125% across libraries). Unresolved *Atp2a1* assignments fell from 5.58% to .72% between day 4 and two months. Even assigning all unresolved adult counts to skip would leave a large developmental difference.

For *Atp2a2*, require the shared upstream splice and either the distal 2a junction or continuity at least 152 bases into the 2b side. Pooled 2b-compatible shares were 23.14%, 19.38%, 10.57%, 7.20%, 9.02%, 5.45% and 6.43% in age order. These counts have poorer precision. At day 36 there are just 266 resolved and the highest library fraction is 36.36%. Continuity may include incompletely processed RNA.

**3/10 for SBMA.** High confidence in the age contrast. This is a calibration of an established developmental switch, with unknown independence of animals and possible age-related sequencing effects. It gives a lab a quantitative positive control.

## P65c · Predicted return after injury

In [SRP196460](https://doi.org/10.1038/s41597-019-0185-4), pair gastrocnemius libraries by day and suffix, four pairs per day. Mean injured minus contralateral differences in percentage points at days 0, 1, 3, 7, 14, 30 and 90 were −.026, +.006, +.445, +1.266, +2.459, +2.049 and +8.804. All **20 of 20** comparisons from day 3 on had more skipping on the operated side under all six counting choices. At day 14, removing any pair gives +2.32 to +2.64 points with the primary definition. Each day is a cross-section with its own controls. A compensating opposite leg can also change.

In [GSE136627](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136627), SRP219834, two weeks after sciatic neurectomy, all seven WT vehicle denervated libraries exceed all eight contralateral ones. These 56 order comparisons reuse libraries and pairing cannot be verified. Totals were 1,132 vs 95 skips, with mean inclusion counts summed over libraries of 111,601.5 vs 186,304.5. Group means of the percentages were 1.057% vs .054%. No assumption of independent control and operated limbs is needed for the ordering.

**4/10.** High confidence for these matrices. Zádor et al. [PMID 17010426, abstract](https://pubmed.ncbi.nlm.nih.gov/17010426/) already report higher SERCA1b RNA with undetectable protein in denervated or stretched adult soleus. [PMID 8947474, abstract on p. 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC1217904/) describes a return during regeneration after muscle damage. The signal could come from altered cell proportions, repair or disuse. A useful check would be a matched muscle series separating injury, unloading and receptor loss at the same ages.

## P65f · An unexpected response to interventions in cut muscle

The GEO treatment protocol and sample titles identify seven vehicle, ten NVS-HD1 and nine inducible *Hdac4* knockout denervated libraries. We examined these arms after choosing the developmental and denervation contrasts. Mean skipping falls from 1.057% to .554% and .301%, respectively. Removing one library from each compared group leaves the two differences at −.647 to −.381 and −.892 to −.634 points.

Is a bigger adult denominator enough to explain it? These are log₂ ratios of **arithmetic group means** after dividing each sample by its total gene coverage. The first comparison uses WT vehicle. The last two share the same denervated reference.

| Measure | Cut / intact | Drug / cut | Knockout / cut |
|---|---:|---:|---:|
| Total Atp2a1 | −.49 | +.22 | +.26 |
| Mean inclusion | −.53 | +.19 | +.25 |
| Skip | +3.78 | −.71 | −1.72 |
| Celf1 | +.45 | −.36 | −.34 |
| Mbnl1 | −1.11 | +.58 | +.56 |
| Chrng | +7.39 | −2.47 | −3.25 |
| Myh3 | +3.73 | −2.07 | −2.58 |
| Myh8 | −.36 | +.58 | +.53 |

The rare event itself changes, including with median-ratio normalization and omission of one library. Regeneration markers disagree. The relative signals for *Uchl1*, *Eda2r*, *Sln* and *Pln* also fall with both interventions. These are exploratory comparisons across 27 genes plus the two splice measures. Co-movement does not assign mediation. [Luo et al., PMID 31618641](https://pubmed.ncbi.nlm.nih.gov/31618641/) report myosin preservation and partial phenotypic protection in the abstract. Access here covered GEO metadata, matrices and the abstract. The full publisher text was unavailable. These interventions have distinct scopes, including a systemic knockout. Neither group has a corresponding intact arm in this matrix, so baseline effects and injury interactions cannot be separated.

**4/10 now, potentially 7/10.** Moderate confidence for treatment-associated RNA changes. Low for a shared mechanism with SBMA. In [Yu et al., Figs. 1–4](https://pmc.ncbi.nlm.nih.gov/articles/PMC2737058/), AR113Q and surgical denervation differ in *Clcn1* splicing despite changes in a splicing regulator. Different events can therefore separate injury-sensitive from more disease-selective RNA responses. Test both in the same muscles with a direct measure of innervation, a validated SERCA1b-specific protein assay and a calcium uptake endpoint. A repeated change in RNA without protein or functional change would leave a state marker and substantially weaken the pump hypothesis.

## Replay

Python 3.12 with pandas, NumPy, SciPy, threadpoolctl, requests and pyahocorasick. Run from this directory. Inputs and checksums are in [the long-read map](../../ligand/segments/atlas_sources.csv), [short-read manifest](../../ligand/segments/sources.json), [original muscle comparison](../../muscle/M09bc-methods.md) and the linked code. Keep intermediate directories between steps.

```sh
set -e
python -B ../../muscle/acquire.py series annot dn mddn sev136627 sev136627md
python -B ../../ligand/segments/reference.py cache results --fetch
python -B ../../ligand/segments/atlas.py cache --fetch
python -B development.py cache results --fetch
python -B injury.py cache series results
python -B balance.py cache series results
python -B plot.py results development.svg
```

[Reference intervals](mouse.py) · [Age](development.py) · [Junction and omission checks](injury.py) · [Independent matrix traversal and gene contrasts](balance.py) · [Figure](plot.py). Direct summation of matrix entries, using fixed row numbers checked against coordinates, reproduced each primary junction sum and group mean. Two files on age, three on short-read counts and two on intervention and coverage comparisons include the secondary and null tests.
