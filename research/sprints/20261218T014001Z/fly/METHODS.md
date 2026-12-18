# Recheck the fly RNA analysis

**H09 · 18 December 2026 UTC · AI-assisted · [Results](README.md)**

At 21:16 the study title was known. The expectation before the data was selective recovery. At 21:17, after reading the design and summary, we chose the mean-CPM filter, half-count transform, independent cross-products, comparison with both references, label and deletion sensitivities and 200-gene split. The 21:19 import failure came before calculation. The exact continuous projection on selected genes, extra filter choices, tissue atlas, detailed checks and deletion refits are exploratory. At 21:23 lower neural transcripts motivated comparing length and tissue. At 21:28, after reading the position summary and atlas column names, we predicted unusually low ganglion or brain scores. Thus the atlas is an independent reference for interpreting one data point, not independent validation of an SBMA effect.

From this directory use Python 3 with numpy, pandas, scipy, requests, openpyxl and minimap2 (tested with 2.27-r1193). Keep inputs and outputs outside the repository.

```sh
d=$(mktemp -d)
python -B fetch.py "$d" basic
python -B geometry.py "$d" "$d/tables"
python -B split.py "$d" "$d/tables"
python -B sensitivity.py "$d" "$d/tables"
python -B figure.py "$d/tables" "$d"
python -B fetch.py "$d" heads
python -B verify.py "$d" "$d/tables" minimap2
python -B fetch.py "$d" thorax
python -B body.py "$d" "$d/tables" minimap2
curl -fL 'https://motif.mvls.gla.ac.uk/downloads/FlyAtlas2_gene_data_2025.xlsx' -o "$d/fatlas.xlsx"
python -B tissues.py "$d" "$d/tables"
```

* [Counts](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE352nnn/GSE352020/suppl/GSE352020_SBMA_raw_counts.csv.gz) SHA-256 `96d9a5135da901f410db75f280fc99d593cf5d80a716030fcaba3c11179ea21b`. [GEO metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352020&targ=gsm&form=text&view=full) `fea841274a1939d6b24ac5aea85f376311cf130397c75d1f4ab4f8901b96cc8d`. No external biological inputs for the primary calculation.
* Read checks use [PRJNA1549808](https://www.ebi.ac.uk/ena/browser/view/PRJNA1549808), first 24 MiB compressed per mate for the two head runs and 16 MiB of mate 1 for each of five thorax runs. Hashes in [verify.py](verify.py) and [thorax.json](thorax.json). These are ordered prefixes and may have tile biases. A change in compression can invalidate the hashes. The raw run matching uses a different aligner and transcript annotation strategy from the original genome counts. Individual best matches can be ambiguous. This is a check on a suspected conflict.
* [Fly cDNA, Ensembl 115](https://ftp.ensembl.org/pub/release-115/fasta/drosophila_melanogaster/cdna/Drosophila_melanogaster.BDGP6.54.cdna.all.fa.gz) and [FlyAtlas 2 documentation](https://flyatlas.gla.ac.uk/FlyAtlas2/?page=help), especially 4.2 and download history. Ganglion refers to the thoracicoabdominal ganglion. The documentation lists two replicates for its FPKM addition. We use adult female profiles including the two spermatheca columns, excluding whole animal and all larval samples. The Atlas provides summary values measured under different conditions from this study.
* `geometry.csv` gives the difference between squared distances and the cross-product. The four normalizations use total counts, median ratios over positive features, upper quartile on retained features and centering over log expression. The filter is label-invariant. An estimated negative squared distance after noise correction can occur near zero. Omit any ratio when its denominator is nonpositive.
* The sign percentages in the main table correspond to `reverse_reuse` and `reverse_split`. Each split uses three Q20 and three Q112 in training, two of each held out, all five SUMO for evaluation. The additional `closer_*_unbalanced` columns in the rerun compare unequal-sized library means and are unsuitable for estimating restoration. The independent sign counts and projected movements answer different questions. The larger projected score can be driven by fewer large differences.
* [sensitivity.py](sensitivity.py) fixes the filter before omitting each library. The deletion sign refit trains on three Q20 and two Q112 and scores against two other Q112. It is a separate post hoc specification. [tissues.py](tissues.py) matches marker transcripts to other genes by Euclidean distance in the scaled two-dimensional space. The tight sensitivity requires all five matches within unit distance. The atlas comparison used one prespecified tissue hypothesis after an exploratory search of the same counts.
