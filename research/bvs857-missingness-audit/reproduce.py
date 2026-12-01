"""Purely arithmetic BVS857 day-85 mean-change sensitivity; no ANCOVA reconstruction."""
from pathlib import Path
from fractions import Fraction
import csv

here = Path(__file__).resolve().parent
with (here / "inputs.csv").open(newline="", encoding="utf-8") as f:
    rows = {r["arm"]: r for r in csv.DictReader(f)}

def read(arm):
    r = rows[arm]
    return tuple(map(int, (r["n_randomized"], r["n_paired_mri"], r["paired_mean_change_cm3"])))

n_a, k_a, d_a = read("BVS857")
n_p, k_p, d_p = read("placebo")
m_a = n_a - k_a
assert m_a > 0 and k_p == n_p, "Formula assumes placebo outcomes complete"
threshold = Fraction(n_a*d_p-k_a*d_a, m_a)
# Printed means have integer precision. Conditional nearest-integer rounding bounds.
half_width = Fraction(n_a+k_a, 2*m_a)
scenarios = [-1000, -800, threshold, -500, -330, -220, d_p, 0, d_a]
with (here / "results.csv").open("w", newline="", encoding="utf-8") as f:
    w = csv.writer(f)
    w.writerow(["missing_active_mean_change_cm3","hypothetical_full_active_mean_change_cm3","full_active_minus_placebo_change_cm3"])
    for x in scenarios:
        active = Fraction(k_a*d_a+m_a*x, n_a)
        w.writerow([f"{float(x):.2f}", f"{float(active):.2f}", f"{float(active-d_p):.2f}"])
print(f"Observed complete-case raw mean contrast: {d_a-d_p:+d} cm3")
print(f"Hypothetical missing-active average giving zero contrast: {float(threshold):.1f} cm3")
print(f"Conditional rounding range: [{float(threshold-half_width):.1f}, {float(threshold+half_width):.1f}] cm3")
assert threshold == -670
assert Fraction(k_a*d_a + m_a*threshold, n_a) == d_p
