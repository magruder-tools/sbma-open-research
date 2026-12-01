#!/usr/bin/env python3
"""Recompute aggregate-only sleep-study quantities (Python 3, standard library).

Public-source inputs: Romigi et al. J Neurol. 2014;261:889–893, DOI
10.1007/s00415-014-7293-z (abstract); Langenbruch et al. Sleep Breath.
2021;25:1399–1405, DOI 10.1007/s11325-020-02253-4 (abstract).
No participant-level records are used or simulated.
"""
from math import comb, sqrt


def wilson(k, n, z=1.959963984540054):
    """Approximate two-sided 95% score interval for a binomial proportion."""
    p = k / n
    denominator = 1 + z*z/n
    center = (p + z*z/(2*n)) / denominator
    spread = z * sqrt(p*(1-p)/n + z*z/(4*n*n)) / denominator
    return center - spread, center + spread


def exact_mcnemar(b, c):
    """Two-sided exact binomial McNemar test conditional on discordance."""
    n = b + c
    return min(1.0, 2 * sum(comb(n, k) for k in range(min(b,c)+1)) / 2**n)


def pct(p):
    return f"{100*p:.1f}%"


def emit():
    # OSA defined as apnea/hypopnea index (AHI) > 5 per hour in both reports.
    print("Observed sample proportions (Wilson 95% intervals; not population prevalence)")
    for label, k, n in [
        ("Romigi 2014 SBMA OSA", 6, 9),
        ("Langenbruch 2021 SBMA OSA", 14, 23),
        ("Langenbruch 2021 chronic-insomnia comparison OSA", 6, 23),
        ("Langenbruch 2021 SBMA nocturnal hypercapnia with capnometry", 3, 16),
    ]:
        lo, hi = wilson(k, n)
        print(f"{label}: {k}/{n} = {pct(k/n)} [{pct(lo)}, {pct(hi)}]")

    print(f"OSA sample proportion difference (2021): {100*(14-6)/23:.1f} percentage points")
    print(f"OSA sample proportion ratio (2021, marginal descriptive): {14/6:.3f}")
    print("Sensitivity IF individually matched 1:1: unknown within-pair OSA overlap")
    print("both OSA | SBMA only | comparison only | neither | exact two-sided McNemar p")
    ps = []
    for a in range(max(0, 14+6-23), min(14,6)+1):
        b, c = 14-a, 6-a
        d = 23-a-b-c
        p = exact_mcnemar(b,c)
        ps.append(p)
        assert min(a,b,c,d) >= 0 and a+b == 14 and a+c == 6 and a+b+c+d == 23
        print(f"{a:8} | {b:9} | {c:15} | {d:7} | {p:.7f}")
    print(f"Exact paired p range across feasible matching tables: {min(ps):.7f}–{max(ps):.7f}")

    measured, total, known_positive = 16, 23, 3
    missing = total - measured
    print("Nocturnal hypercapnia missing-status sensitivity (selected 23-person SBMA cohort)")
    print(f"Capnometry unavailable: {missing}/{total} ({pct(missing/total)})")
    print(f"Extreme whole-cohort bounds: {known_positive}/{total} to "
          f"{known_positive+missing}/{total} ({pct(known_positive/total)}–"
          f"{pct((known_positive+missing)/total)})")
    # Three observed hypercapnia-positive participants could be among either
    # 14 OSA-positive or nine OSA-negative participants.
    possible_hyp_without_osa = list(range(max(0, known_positive - 14), min(known_positive, total-14)+1))
    print(f"Observed hypercapnia-positive participants without OSA: "
          f"{min(possible_hyp_without_osa)}–{max(possible_hyp_without_osa)} compatible with marginals")
    assert abs((14-6)/23 - 8/23) < 1e-12


if __name__ == "__main__":
    emit()
