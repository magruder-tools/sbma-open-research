# Which short androgen receptor are we measuring?

**29 December 2026 · Exploratory SBMA reanalysis.** [Evidence plan](plan.md) · [Version plan](version-plan.md) · [Human tissue results](tissues.md) · [Protein evidence](protein.md) · [Reproduce](methods.md)

**Save the species, full versioned transcript, translation start and intended product together.** Two distinct leads for spinal and bulbar muscular atrophy (SBMA) share an alias. A separate version problem changes what one transcript number means. Both matter before combining evidence.

| Intended meaning | Reference or description | What the evidence can say |
|---|---|---|
| Full-length human androgen receptor (AR) | [NP_000035.2](https://www.ncbi.nlm.nih.gov/protein/NP_000035.2) · 920 amino acids | Includes the repeat-bearing N-terminal region. Length varies with genotype. |
| AR-A in [Chierichetti et al., 2026](https://pmc.ncbi.nlm.nih.gov/articles/PMC13669589/) | Proposed initiation at the second methionine, residue 191 on this human reference · 730 residues | The intact short product would exclude the repeat. Endogenous initiation, abundance and product identity in adult SBMA tissue are open questions. |
| AR45, AR-2 in the [2021 SBMA study](https://pmc.ncbi.nlm.nih.gov/articles/PMC8378820/) | [NP_001011645.1](https://www.ncbi.nlm.nih.gov/protein/NP_001011645.1) = P10275-2 · 388 residues | Alternative exon, seven-residue opening followed by the last 381 residues of the long protein. A distinct source of evidence for AR biology. |
| AR-V7 and AR4 | P10275-3 and -4 · 644 and 648 residues | Both share the sequence at the proposed internal start in the long form. They have different C termini. |
| A fragment of longer AR | Identity depends on the actual ends and processing | Apparent size or one retained antibody epitope cannot identify the route of production. |

**A direct database trap.** [UniProt P10275 entry version 311](https://rest.uniprot.org/unisave/P10275?format=txt&versions=311), dated 4 November 2026, lists “AR-A” and “Variant AR45” as synonyms of P10275-2. The sequence of that entry matches the 388-residue RefSeq protein exactly. Searching by the name AR-A can therefore deliver an entirely different molecule from the one in the 2026 paper. This concerns nomenclature across sources. It does not suggest either research group used the wrong product. [Crosswalk](results/references.csv)

## A transcript identifier that changes meaning

The **versioned** 2021 citation ENST00000396043.2 is supported by the archived records. Dropping the version loses that protection.

| Ensembl release checked | Transcript suffix | Predicted product | Transcript classification | Entire 1,728-base .2 RNA within it? |
|---|---:|---:|---|---|
| 95 | .2 | 388 aa, exact AR45 | Protein coding | Yes, bases 1–1,728 |
| 103 | .3 | 92 aa | Nonsense-mediated decay | Yes, bases 110–1,837 |
| 113 | .4 | 612 aa | Nonsense-mediated decay | Yes, bases 2,796–4,523 |
| RefSeq [NM_001011645.3](https://www.ncbi.nlm.nih.gov/nuccore/NM_001011645.3) | different identifier | 388 aa, exact AR45 | Reviewed mRNA | Yes, bases 2,194–3,921 |

Ensembl 100 and 115 provide additional checks on the .2 and .4 peptide assignments. The later Ensembl classification is a prediction. These records do not show a 92- or 612-residue species in vivo. [CCDS history](https://www.ncbi.nlm.nih.gov/CCDS/CcdsBrowse.cgi?REQUEST=SHOW_HISTORY&DATA=43965&BUILDS=ALLBUILDS) lists CCDS43965.1, also cited in 2021, as retained in release 22 and withdrawn in release 24 (10 August 2022) for inconsistent annotation, no match. RefSeq still annotates AR45. This is a loss of consensus, with no experimental disproof implied. [Releases](results/releases.csv) · [Containment](results/containment.csv)

## The feature that changes the interpretation

**Every base of the old short transcript occurs in all three longer records.** Its final splice junctions and entire AR45 coding region are shared. There is no internal sequence feature unique to the old transcript relative to these longer records. Evidence for a particular 5′ end, transcript continuity or distinctive upstream sequence can discriminate where an ordinary internal read cannot.

The RefSeq record explicitly marks a 23-repeat feature at bases 696–764, upstream of its annotated AR45 coding region at 2,308–3,474. Ensembl .4 contains that repeat region too. In fact **bases 603–4,523 of .4 match bases 1–3,921 of this RefSeq RNA exactly**. Yet Ensembl assigns a product sharing its first 539 amino acids with canonical AR, and RefSeq assigns the 388-residue AR45 product. The 2021 study and [earlier literature](https://pubmed.ncbi.nlm.nih.gov/15634333/) concern an alternative start and protein. The repeat in a longer reference RNA does not establish translation of a repeat-containing protein, expanded repeats in these samples, or toxicity.

The annotation difference has two practical consequences.

1. A measured exon 1b–2 junction is compatible with multiple RNAs. A conditional estimate from a quantification model depends on which alternatives are in its index and on how well the ends were measured. A low count for .3 cannot be interpreted as a failed replication of .2 by identifier alone.
2. A signal from the canonical first exon and a signal from 1b can come from a shared RNA. The interpretation of two measurements as disjoint pools needs transcript-level evidence. Conversely, an RNA measurement does not settle which translation start is used. The 2021 study reports other evidence, including tagged endogenous protein in engineered human myoblasts. This analysis does not re-evaluate that result or the introduced-protein studies.

**What to ask for.** When reusing existing SBMA data, request the exact annotation release, whether exon 1b was the first exon or an internal one in the reference, how the 5′ end was supported, and the evidence linking the protein to its intended start. For junction tables check how short and long introns were filtered. A [matched public tissue analysis](tissues.md) shows why.

A complementary [CAGE analysis](caps.md) asks whether published cap data support a local RNA start.
