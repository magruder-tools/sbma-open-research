# Does an AR45 transcript count always mean the same thing?

**22:30 UTC, 29 Dec 2026 · Follow-up after observing a database-name conflict.**

The [2021 SBMA report](https://pmc.ncbi.nlm.nih.gov/articles/PMC8378820/) cites ENST00000396043.2 for an alternative first exon and AR45. We have seen that the Ensembl 91 and 95 predicted proteins match the 388-residue RefSeq entry, whereas versions .3 and .4 of that transcript in Ensembl 103 and 113 predict 92 and 612 residues. The CCDS record is marked withdrawn in release 24. [RefSeq RNA](https://www.ncbi.nlm.nih.gov/nuccore/NM_001011645.3) contains a surprising annotated 23-repeat feature upstream of the AR45 coding region.

Before inspecting RNA alignments, check whether the downstream junction and the coding region can be shared between RNAs that differ in retention of the repeat-bearing region. Check for evidence for the upstream junction as a separate question. Use complete reference records, versioned labels and an independent transcript catalogue or observational data where possible. The annotation of a possible product does not establish its translation. Splice junction counts in isolation cannot establish which distant features coexist on one molecule. We have requested files including public tissue resources and do not yet know coverage.
