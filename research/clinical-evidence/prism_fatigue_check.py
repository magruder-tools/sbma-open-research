#!/usr/bin/env python3
"""Enumerate feasible PRISM-SBMA Table 3 fatigue counts and exact Fisher p-values.

Inputs are published aggregate percentages and subgroup-size ceilings.
No individual patient-level data or external dependencies are used.
"""
import csv
from fractions import Fraction
from math import comb
from pathlib import Path

ROWS = (
    ('Disease duration >18.5 years vs <=18.5 years', '94.7', 96, '98.4', 133, '0.02'),
    ('CAG repeat count >43 vs <=43', '97.8', 96, '90.6', 32, '0.01'),
)


def possible_counts(displayed: str, ceiling: int, allow_truncation: bool):
    percentage = Fraction(displayed)
    unit = Fraction(1, 10 ** len(displayed.partition('.')[2]))
    for n in range(1, ceiling + 1):
        for k in range(n + 1):
            value = Fraction(100 * k, n)
            rounded = percentage - unit / 2 <= value < percentage + unit / 2
            truncated = percentage <= value < percentage + unit
            if rounded or (allow_truncation and truncated):
                yield k, n


def fisher_two_sided(k1: int, n1: int, k2: int, n2: int) -> Fraction:
    """Sum fixed-margin hypergeometric probabilities no larger than observed."""
    positive = k1 + k2
    total = n1 + n2
    denominator = comb(total, positive)
    observed_weight = comb(n1, k1) * comb(n2, k2)
    lower = max(0, positive - n2)
    upper = min(n1, positive)
    weights = (comb(n1, k) * comb(n2, positive - k) for k in range(lower, upper + 1))
    return Fraction(sum(w for w in weights if w <= observed_weight), denominator)


def calculate():
    for label, p1, cap1, p2, cap2, reported in ROWS:
        for allow_truncation in (False, True):
            possible1 = tuple(possible_counts(p1, cap1, allow_truncation))
            possible2 = tuple(possible_counts(p2, cap2, allow_truncation))
            values = [fisher_two_sided(k1, n1, k2, n2)
                      for k1, n1 in possible1 for k2, n2 in possible2]
            yield (label, 'rounding_or_truncation' if allow_truncation else 'rounding',
                   p1, cap1, p2, cap2, reported, len(values),
                   f'{float(min(values)):.9f}', f'{float(max(values)):.9f}')


if __name__ == '__main__':
    output = Path(__file__).with_name('prism_fatigue_results.csv')
    columns = ('comparison', 'display_assumption', 'group_1_percent', 'group_1_max_n',
               'group_2_percent', 'group_2_max_n', 'reported_p', 'possible_tables', 'min_p', 'max_p')
    with output.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(calculate())
    print(output.name)
