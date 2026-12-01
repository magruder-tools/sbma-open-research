#!/usr/bin/env python3
"""Conditional paired-t reproducibility check of published aggregate summaries.

No participant data, clinical recommendations, or external dependencies.
Each assumed sample size is tested under ordinary nearest decimal rounding.
"""
from __future__ import annotations

import csv
from pathlib import Path
from math import atan, cos, sin, sqrt, pi

ROOT = Path(__file__).resolve().parent


def cos_integral(m: int, theta: float) -> float:
    """Integral of cos(x)^m from theta to pi/2 (integer m >= 0)."""
    if m == 0:
        return pi / 2 - theta
    if m == 1:
        return 1 - sin(theta)
    return ((m - 1) * cos_integral(m - 2, theta)
            - sin(theta) * cos(theta) ** (m - 1)) / m


def two_sided_t_p(t: float, df: int) -> float:
    theta = atan(abs(t) / sqrt(df))
    return cos_integral(df - 1, theta) / cos_integral(df - 1, 0.0)


def t_critical(df: int, alpha: float = .05) -> float:
    lo, hi = 0.0, 100.0
    for _ in range(100):
        mid = (lo + hi) / 2
        if two_sided_t_p(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def round_half_width(digits: int) -> float:
    return .5 * 10 ** -digits


def analyze(row: dict[str, str], n: int) -> dict[str, str | int]:
    mean, sd = float(row["mean_change"]), float(row["plus_minus"])
    r = round_half_width(int(row["mean_sd_printed_decimals"]))
    p0 = float(row["p_reported"])
    rp = round_half_width(int(row["p_printed_decimals"]))
    p_mid = two_sided_t_p(mean / sd * sqrt(n), n - 1)
    p_low = two_sided_t_p((mean + r) / (sd - r) * sqrt(n), n - 1)
    p_high = two_sided_t_p((mean - r) / (sd + r) * sqrt(n), n - 1)
    p_report_low, p_report_high = p0 - rp, p0 + rp
    # Include both boundaries conservatively; no tie affects conclusion.
    compatible = p_low <= p_report_high and p_high >= p_report_low
    crit = t_critical(n - 1)
    lo = mean - crit * sd / sqrt(n)
    hi = mean + crit * sd / sqrt(n)
    ci_lower_min = mean - r - crit * (sd + r) / sqrt(n)
    ci_lower_max = mean + r - crit * (sd - r) / sqrt(n)
    return {
        "endpoint": row["endpoint"], "assumed_n": n,
        "p_center": f"{p_mid:.6f}",
        "p_min_rounding": f"{p_low:.6f}",
        "p_max_rounding": f"{p_high:.6f}",
        "reported_p": f"{p0:.2f}",
        "reported_p_min_rounding": f"{p_report_low:.6f}",
        "reported_p_max_rounding": f"{p_report_high:.6f}",
        "nearest_rounding_compatible": "yes" if compatible else "no",
        "nominal_ci95_lower_center": f"{lo:.6f}",
        "nominal_ci95_upper_center": f"{hi:.6f}",
        "ci95_lower_min_rounding": f"{ci_lower_min:.6f}",
        "ci95_lower_max_rounding": f"{ci_lower_max:.6f}",
    }


def holm_adjust(ps: list[float]) -> list[float]:
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    out = [0.0] * len(ps)
    running = 0.0
    for j, i in enumerate(order):
        running = max(running, min(1.0, ps[i] * (len(ps) - j)))
        out[i] = running
    return out


def main() -> None:
    with (ROOT / "inputs.csv").open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    all_results = [analyze(row, n) for row in rows
                   for n in range(2, int(row["randomized_n"]) + 1)]
    with (ROOT / "results.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(all_results[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(all_results)
    compatible_ns = {
        row["endpoint"]: {r["assumed_n"] for r in all_results
                          if r["endpoint"] == row["endpoint"]
                          and r["nearest_rounding_compatible"] == "yes"}
        for row in rows
    }
    common_n = set.intersection(*compatible_ns.values())
    assert common_n == {9}
    p_at_complete = [r for r in all_results if r["assumed_n"] == 8]
    assert [r["nearest_rounding_compatible"] for r in p_at_complete] == ["yes", "no"]
    holm = holm_adjust([float(row["p_reported"]) for row in rows])
    assert holm == [.06, .06]
    # Independent reference checks: SciPy stats.t.sf previously verified values.
    assert abs(two_sided_t_p(1.9 / 2.3 * sqrt(8), 7) - .052110729561157726) < 1e-12
    assert abs(two_sided_t_p(15.6 / 17.9 * sqrt(8), 7) - .04314809152746) < 1e-12
    print("n=8 summaries:", p_at_complete)
    print("compatible n by endpoint:", {k: sorted(v) for k, v in compatible_ns.items()})
    print("common n:", sorted(common_n))
    print("post hoc Holm of printed p values:", holm)


if __name__ == "__main__":
    main()
