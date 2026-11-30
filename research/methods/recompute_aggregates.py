#!/usr/bin/env python3
"""Recompute selected published aggregate arithmetic (standard library only)."""
import csv
from pathlib import Path


def ratio(n1, d1, n2, d2):
    return (n1 / d1) / (n2 / d2)


def intersection_bounds(population, subset_counts):
    return max(0, sum(subset_counts) - (len(subset_counts) - 1) * population), min(subset_counts)


def results():
    for label, n1, d1, n2, d2 in [
        ('European', 5624, 429577, 277, 428619),
        ('African', 51, 9124, 3, 8936),
        ('Admixed American', 15, 835, 2, 826),
        ('South Asian', 146, 9726, 5, 9744),
    ]:
        yield 'GE-01', label + ' exome/genome rate ratio', ratio(n1, d1, n2, d2)
    yield 'GE-02', 'Conservative lower bound on European rate ratio', ratio(5624, 429577, 991, 428619)
    yield 'GE-03', 'Lower bound on paired genome-positive/exome-negative proportion', 11 / 22
    yield 'GE-03', 'Upper bound on paired genome-positive/exome-negative proportion', 14 / 22
    yield 'GE-05', 'Male-genome frequency reciprocal, Ibañez et al.', 33290 / 13
    yield 'TE-04', 'AJ201 walking active proportion among plotted active recipients', 11 / 17
    yield 'TE-04', 'AJ201 walking placebo proportion among plotted placebo recipients', 4 / 6
    yield 'TE-04', 'AJ201 active recipients among plotted walking responders', 11 / 15
    for arm, population, counts in [('active', 17, [11, 10, 13]), ('placebo', 6, [4, 1, 2])]:
        lower, upper = intersection_bounds(population, counts)
        yield 'TE-05', arm + ' minimum satisfying all three', lower
        yield 'TE-05', arm + ' maximum satisfying all three', upper
    yield 'TE-07', 'Dutasteride fall risk ratio', ratio(9, 25, 16, 25)
    low, high = intersection_bounds(26, [25, 25])
    yield 'CO-03', 'Minimum shared MRI and walk observations', low
    yield 'CO-03', 'Maximum shared MRI and walk observations', high
    yield 'CO-04', 'Paired measured walks crossing all three thresholds', 4 / 9
    yield 'CO-04', 'Crossed threshold and declined on walking item among threshold crossers', 2 / 4
    for rating, k, n in [('unchanged', 15, 34), ('slightly worse', 14, 31), ('much worse', 12, 15)]:
        yield 'CO-05', rating + ' proportion with modified scale decline', k / n
    yield 'CO-07', 'Clinic sample monthly falls lower bound', 42 / 83
    yield 'CO-07', 'Clinic sample monthly falls upper bound', (42 + 22) / 83
    yield 'CO-12', 'Any ECG abnormality proportion', 70 / 144
    yield 'CO-12', 'Reported Brugada pattern proportion', 17 / 144
    yield 'DE-03', 'FY2025 under-75 age eligibility ceiling', (1783 - 305) / 1783
    yield 'DE-03', 'FY2015 under-75 age eligibility ceiling', 1066 / 1230
    yield 'DE-05', 'Difference in proportion waiting at least ten years', 14 / 35 - 25 / 110
    for name, count in [('abstract total', 101), ('body total', 103), ('male cases alone', 72)]:
        yield 'DE-07', name + ' per million total residents', 1000000 * count / 5424687


if __name__ == '__main__':
    path = Path(__file__).with_name('aggregate_results.csv')
    with path.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(('evidence_id', 'quantity', 'calculated_value'))
        writer.writerows((eid, label, f'{value:.9f}') for eid, label, value in results())
    print(path.name)
