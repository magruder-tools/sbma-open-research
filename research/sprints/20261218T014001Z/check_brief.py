"""Recompute the principal arithmetic in the SBMA brief. Python 3.10+, standard library.
Uses saved aggregates. The linked study pages document raw-data replay and limits.
Run with python3 check_brief.py from an extracted sprint or a repository checkout.
"""
from pathlib import Path
import csv
from itertools import product
from decimal import Decimal as D

base = Path(__file__).resolve().parent


def rows(path):
    with (base / path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def check(name, actual, expected):
    if actual != expected:
        raise ValueError((name, actual, expected))
    print(name, actual)


def improvement(row, ref):
    d, t = (float(row[k + '_less_' + ref]) for k in ('D', 'T'))
    return d * float(row['D_less_W']) > 0 and abs(t) < abs(d)


distances = rows('comparator/results/gene_distances.csv')
for subset, expected in [('Totally', [284, 273, 49, 36, 17]), ('all', [673, 662, 131, 102, 56])]:
    keep = [r for r in distances if subset == 'all' or r['class'] == subset]
    counts = [sum(all(improvement(r, z) for z in refs) for r in keep)
              for refs in [('W',), ('Mveh',), ('midWT',), ('Mveh', 'midWT')]]
    check('X02 ' + subset + ' eligible, own, male vehicle, two-month, both', [len(keep), *counts], expected)

background = {r['genes']: r for r in rows('comparator/results/background.csv') if r['reference'] == 'Mveh'}
check('X02 follow-up, farther from male vehicle, listed and unlisted expressed genes',
      [int(background[g][k]) for g in ('listed_expressed', 'unlisted_expressed') for k in ('farther', 'n')],
      [444, 507, 10748, 13336])

effect = next(r for r in rows('muscle/results/workbook_overlap.csv')
              if r['age_month'] == '2' and r['subset'] == 'all')
check('M06 eight weeks, same direction among overlapping rescues',
      [int(effect[k]) for k in ['same_rescued', 'classified_rescued']], [302, 303])
marker = [r for r in rows('muscle/results/raw_identity.csv') if r['metric'] == 'muscle']
check('M05 marker ranges by deposited group',
      {r['group']: (int(r['min_per100k']), int(r['max_per100k'])) for r in marker},
      {'WT': (14, 16), 'disease': (6364, 12295), 'treated': (1488, 2340)})

for block, expected in [('first', [708, 93.82, 0.95, 0.36]), ('second', [633, 90.43, 0.68, 0.26])]:
    calls = rows('strain/results/shared_chr.csv')
    means = []
    for g in 'WDT':
        z = [r for r in calls if r['block'] == block and r['group'] == g]
        n = sum(int(r['sites']) for r in z)
        if n != expected[0]:
            raise ValueError((block, g, n))
        means.append(round(100 * sum(int(r['sites']) * float(r['fraction']) for r in z) / n, 2))
    check('X10 ' + block + ' sites and position-weighted percent W D T', [n, *means], expected)

assays = [r for r in rows('assay/platelets/joint.csv') if r['group'] in
          ('all_A0_Z1', 'all_A1_Z0', 'all_A1_Z1')]
check('R17 union, NIH up/UCL down, reverse, discordant hits, concordant hits',
      [sum(int(r[k]) for r in assays) for k in ['n', 'both', 'rev', 'disc6', 'same40']],
      [568, 472, 7, 5, 0])
density = {r['group']: D(r['reported_mean_pct']) for r in rows('fractures/results/density.csv')
           if r['nominal_week'] == '48'}
check('B08d percentage point differences, active minus placebo',
      [density['early'] - density['delayed'], density['11_active'] - density['11_placebo']],
      [D('-5.33'), D('-5.64')])
phase = rows('fractures/results/phase_checks.csv')
initial = total = 0
for r in phase:
    n = int(r['early_06']) + int(r['delayed_06'])
    both = int(r['early_144']) + int(r['delayed_144'])
    if both - n != int(r['extension_from_pools']) or both - n != int(r['extension_from_arms']):
        raise ValueError(r['term'])
    initial += n
    total += both
check('B08h coded events, initial and additional', [initial, total - initial], [4, 38])


def overlaps(n, residue, multiple):
    return [k / residue for k in range(max(0, residue + multiple - n), min(residue, multiple) + 1)]


# Banno et al. Figure 1A–B. Use all feasible overlaps of the published margins.
gaps = [100 * (a - b) for a, b in product(overlaps(53, 48, 37), overlaps(58, 45, 17))]
check('W13 all possible within-residue sample differences in points',
      [round(min(gaps), 1), round(max(gaps), 1)], [28.9, 68.2])
