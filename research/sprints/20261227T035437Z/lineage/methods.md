# Read checks beyond the strain panel

**27 December 2026, 12:28 UTC · Laboratory mouse RNA only.** [Dated prediction](forecast.md) · [Filtering counts](results/flow.csv) · [Prior study records](../../20261218T014001Z/strain/methods.md)

## Selection before comparator scoring

Four publicly archived libraries in [GSE193539](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193539) carry wild-type quadriceps labels. Write W for those labels. Using the first million complete first mates of each, 64 windows in 58 genes on 17 autosomes survive. Of those, 29 windows in 28 genes carry a transversion. No comparator was scored on these windows during discovery.

1. [C++ program](tally.cpp). Sort overlapping 31-base windows present ≥3 times in each of SRR17582220 and SRR17582219. Require Phred ≥20 throughout and ≥30 at the center. Choose strand using only the aligned 15-base flanks, taking the lexicographically smaller orientation and dropping ties. This leaves 6,405,784 and 6,304,770 distinct recurrent words respectively, with 3,585,762 distinct flank pairs carrying a common central base.
2. Screen every cDNA record in two [Ensembl release 102 references](../../20261218T014001Z/strain/reference.tsv). Keep flank pairs pointing to one autosomal gene ID, one transcript orientation and one center base in each reference, with the same gene symbol, chromosome, orientation and base across references. Require a recurrent W center that differs from that base. There are 2,376 candidate flanks after GRCm38 alone and 91 after checking A_J_v1. The panel is distinct from the [earlier strain differences](../../20261218T014001Z/strain/). A site here denotes a unique pair of flanks within that filter, without a claim of unique genomic mapping. Isoforms of the same gene can contribute.
3. [Count](score_reads.py) all center bases at those 91 pairs, including third bases in the denominator. For W, use the same million reads per library. Require the differing base at ≥2 offsets within each discovery library (88 left), at ≥20% in both (80 left), then at least twice and ≥20% in each of the two remaining W libraries (64 left). The offset rule reduces one type of duplication. It does not count independent molecules. [A separate Python implementation](replay.py) uses direct string comparisons, reconstructing the flanks from transcript coordinates. All 91 counts, base totals, distinct-offset indicators, orientation and interior counts agree in all four W libraries. This replay shares the candidate list.
4. [Planned comparison](compare.py). Use all complete reads in each comparator prefix, at the fixed sizes in [stage.py](stage.py). Pool counts by site and group. Keep positions with ≥3 bases in each primary comparison group. Average fractions across sites within gene and then equally across genes. Exploratory challenges will vary coverage, require the center at least 20 bases from either end, require additional groups at the same sites or omit a gene or chromosome. Coverage varies with expression, read length, chemistry and quality. The individual-library rows use only the covered sites in the common set.

Shared RNA bases could reflect strain variation missing from the references, editing, related cell lines, paralogs, amplification, reference annotation or other technical effects. A direct DNA comparison to verified reference material would be more informative. These are descriptive consistency checks of archived data.

## Replay from a complete repository checkout

Use Python 3.12, g++ with C++17 and zlib headers. Keep assertions enabled. Supply three new paths outside the checkout for the cache, scratch and calculated results. Fetches can fail transiently. Repeating the first command resumes complete eight-MiB blocks and checks against earlier prefix hashes. See the input sizes in the fetch code. Compressed prefixes intentionally end mid-stream. Use only complete FASTQ records.

```sh
python3 stage.py "$cache"
mkdir -p "$scratch" "$results"
g++ -O3 -std=c++17 -Wall -Wextra tally.cpp -lz -o "$scratch/tally"
"$scratch/tally" discover "$cache" "$scratch/panel.tsv"
python3 score_reads.py "$scratch/tally" "$cache" "$scratch"
python3 replay.py "$cache" "$scratch"
python3 compare.py "$cache" "$scratch" "$results"
```

The intermediate panel and detailed counts are local files. No sequencing reads accompany this record.

## Additional genome and reverse checks

The [input manifest](inputs.tsv) supplies SHA-256 for the prefixes and transcript files. Compare with the regenerated manifest. The genome and two variant catalogs are checked separately by [reference.py](reference.py). [uniqueness.cpp](uniqueness.cpp) scans the GRCm38 primary assembly in both orientations with the center base masked. Exact uniqueness additionally requires the expected central base and chromosome. Strict uniqueness rules out any second genomic placement within one flank substitution. [catalog.py](catalog.py) also excludes a catalog SNP anywhere in the 31-base window in A_J or C57BL_6NJ. The latter is a different substrain from the C57BL/6J reference. A negative list is not proof of absence. The genomic filter also rejects genuine splice-spanning words without a contiguous genomic match.

```sh
cmp inputs.tsv "$cache/inputs.tsv"
python3 reference.py "$cache"
g++ -O3 -std=c++17 -Wall -Wextra uniqueness.cpp -lz -o "$scratch/unique"
genome="$cache/Mus_musculus.GRCm38.dna.primary_assembly.fa.gz"
"$scratch/unique" "$scratch/panel.tsv" "$genome" "$scratch/hits.tsv"
python3 catalog.py "$cache" "$scratch"
python3 specificity.py "$cache" "$scratch" "$results"
rev="$scratch/reverse"
mkdir -p "$rev"
"$scratch/tally" reverse "$cache" "$rev/panel.tsv"
"$scratch/unique" "$rev/panel.tsv" "$genome" "$rev/hits.tsv"
python3 catalog.py "$cache" "$rev"
python3 score_reads.py "$scratch/tally" "$cache" "$rev"
python3 replay.py "$cache" "$rev"
python3 reverse.py "$cache" "$rev" "$results"
```

The reverse run uses all available complete reads in the two fixed MN1 prefixes. It requires the same recurrent bases at multiple offsets, chosen without W, a depth of at least three and a fraction of at least .20 in each. These filters precede the shared-site requirement in W, Neuro2a and NSC-34. The new executable also regenerated the original 91-row panel byte for byte. Both panels were checked on 31 libraries with the separate string implementation. Distinguish alternate groups from genuinely new reference cell lines.

The mouse comparison is [summarized here](README.md).
