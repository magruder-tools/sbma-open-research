"""X02 follow-up, 21 December 2026. How do genes off the published list behave against the outside control?

Usage: python3 background.py CACHE OUT
CACHE holds GSE193539_Raw_gene_counts_matrix.txt.gz and
GSE202787_Raw_gene_count_matrix.tsv.gz, as listed in inputs.csv.
One outside reference only (male vehicle quadriceps). Descriptive, no P values.
"""
import csv
import hashlib
import sys
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
FILES = ['GSE193539_Raw_gene_counts_matrix.txt.gz', 'GSE202787_Raw_gene_count_matrix.tsv.gz']
MALE_VEHICLE = ['M1', 'M3', 'M5', 'M7', 'M9', 'M11']


def load(cache):
    with (HERE / 'inputs.csv').open(newline='') as f:
        want = {r['file']: r['sha256'] for r in csv.DictReader(f)}
    for name in FILES:
        if hashlib.sha256((cache / name).read_bytes()).hexdigest() != want[name]:
            raise ValueError(name + ' differs from the recorded source')
    study = pd.read_csv(cache / FILES[0], sep='\t', index_col=0)
    outside = pd.read_csv(cache / FILES[1], sep='\t', index_col=0)
    outside = outside.loc[~outside.index.str.startswith('__'), MALE_VEHICLE]
    ids = study.index.intersection(outside.index)
    study, outside = (x.loc[ids] / x.loc[ids].sum() * 1e6 for x in (study, outside))
    # GEO sample order: four WT, three AR100Q saline, five AR100Q treated.
    groups = {'W': study.iloc[:, :4], 'D': study.iloc[:, 4:7], 'T': study.iloc[:, 7:], 'Mveh': outside}
    return groups


def main(cache, out):
    g = load(cache)
    cpm = pd.DataFrame({k: v.mean(axis=1) for k, v in g.items()})
    x = np.log2(cpm + .5)
    expressed = pd.concat(g.values(), axis=1).max(axis=1) >= 5
    listed = pd.read_csv(HERE / 'results/gene_distances.csv').set_index('id')
    listed_ids = listed.index.intersection(x.index)
    pool = x.index[expressed].difference(listed_ids)

    # Match on mean abundance in D and in the outside control, quintile by quintile.
    rng = np.random.default_rng(20261221)
    level = x[['D', 'Mveh']].mean(axis=1)
    edges = np.quantile(level[listed_ids], np.linspace(0, 1, 11))
    matched = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        n = int(((level[listed_ids] >= lo) & (level[listed_ids] < hi)).sum())
        near = level[pool].index[(level[pool] >= lo) & (level[pool] < hi)].to_numpy()
        matched += list(rng.choice(near, min(5 * n, len(near)), replace=False))

    sets = {'listed_total': listed_ids[listed.loc[listed_ids, 'class'] == 'Totally'],
            'listed_all': listed_ids,
            'listed_expressed': listed_ids[expressed[listed_ids]],
            'unlisted_matched': pd.Index(matched),
            'unlisted_expressed': pool}
    rows = []
    for ref in ('W', 'Mveh'):
        d, t = (x['D'] - x[ref]).abs(), (x['T'] - x[ref]).abs()
        for name, ids in sets.items():
            rows.append(dict(reference=ref, genes=name, n=len(ids), farther=int((t[ids] > d[ids]).sum()),
                             farther_pct=round(100 * float((t[ids] > d[ids]).mean()), 1),
                             median_abs_D=round(float(d[ids].median()), 3),
                             median_abs_T=round(float(t[ids].median()), 3)))
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out / 'background.csv', index=False)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:3]))
