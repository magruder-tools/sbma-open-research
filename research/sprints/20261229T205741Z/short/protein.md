# What would an apparent protein hit actually identify?

**29 December 2026** · [Overview](README.md) · [Previous blot and literature audit](../../20261227T035437Z/short/) · [Reproduction](methods.md)

[Chierichetti and colleagues](https://pmc.ncbi.nlm.nih.gov/articles/PMC13669589/) found effects of a deliberately expressed shorter receptor in cellular and fly models. An unresolved question is whether the corresponding protein occurs naturally in the relevant tissues. Here are three ways to avoid over-counting the evidence.

## 1. A predicted match is easy to find

In [a 2026 proteomics study](https://doi.org/10.1186/s13059-026-04120-z), Supplementary Table S1 contains 453,341 unique candidate identifiers but just 206,437 distinct sequences. Rows **44,405, 59,795 and 65,910** give an exact match to the same 22-residue opening predicted from the second methionine of full-length human AR. The sources are P10275, P10275-3 and P10275-4. The neighboring P10275-2 row is **different**, as expected for AR45. Those three matches are a single possible sequence in a computational search space. [All AR rows](results/target_rows.csv)

The separate GB2 and HeLa quantitative tables list 470 and 451 distinct identifiers of this class, 794 in union. Every identifier maps back to S1. Neither table lists AR among its ordinary proteins or includes a candidate matching the proposed opening. Even among 220 second-methionine candidates of length 22 for which the corresponding base accession appears in either ordinary protein table, none is named in the candidate results. None of their 138 distinct sequences (collapsing I and L) is recovered by another listed candidate ID. At lengths 20–24 just **3 of 1,206** such identifiers recur. These are descriptive overlaps in selected tables, with no estimate of analytical sensitivity. [Screen](results/s1_screen.csv) · [Background](results/background.csv)

## 2. A non-hit in these cells says very little

Two additional checks used the [2023 HEK293T cytosol study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10267514/) and [2017 HEK293T N-termini](https://doi.org/10.1038/s41598-017-06314-9). The 2023 table has 3,306 N-terminal rows. The 2017 tables include 790 putative alternative-start entries. We found no relevant AR accession or sequence hit under the stated rules. The cell context, compartment, protein abundance, reporting thresholds and candidate selection limit these results. There was no search of raw spectra. No evidence of absence in human spinal cord or muscle follows. [2023](results/cytosol.csv) · [2017](results/earlier_termini.csv)

## 3. Even a real signal would leave two questions

In the Ensembl 113 human peptide catalogue, the opening sequences tested each occur in seven records, all at AR, and none at an annotated product start or a standard tryptic cleavage boundary. This holds if the first methionine is omitted and when I and L are treated as indistinguishable. The 734-residue ENSP00000379359.3 product even has a similar length, but shares the first 724 residues of the long receptor and lacks its canonical tail. Annotation is not tissue expression. Native mouse results differ, and native numbering cannot safely be applied to the study's humanized exon. [References](results/references.csv) · [Species](results/sites.csv) · [Uniqueness](results/uniqueness.csv)

The sequence could help identify a **new end at AR**. It cannot establish which downstream tail belongs to that end, or whether translation or earlier proteolysis generated it. [Gregory et al.](https://pubmed.ncbi.nlm.nih.gov/11719283/) give a reason to consider cleavage. [Barbaro et al.](https://pubmed.ncbi.nlm.nih.gov/17408421/) provide a reason to take downstream initiation seriously in an early frameshift context. Neither resolves the normal adult tissue question. The most useful missing evidence would jointly address native initiation, whole-product identity, tissue handling and absolute quantities of both forms on comparable scales.
