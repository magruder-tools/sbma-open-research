"""P49. Conditional specimen overlap, QC and exact specificity planning.
Python 3.10+ with scipy and numpy. No participant-level data or simulation.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.stats import beta, binom

HERE = Path(__file__).resolve().parent


def write(name, rows):
    rows = list(rows)
    with (HERE/(name+".csv")).open("w", newline="") as out:
        writer = csv.DictWriter(out, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


# First visit maximum count across matrices by diagnosis in the CReATe Aug 2025 table.
# Order is ALS (+ALS-FTD), PMA, PLS, HSP, other diagnoses, controls.
MAX_BY_DX = [847, 28, 63, 176, 28, 126]
NON_ALS = sum(MAX_BY_DX[1:])
SCENARIO = 708+217+610  # last value estimated, not an empirical cap
MATRICES = {
    "urine_serum_V1": (837, 847),
    "urine_plasma_V1": (837, 605),
    "urine_serum_plasma_V1": (837, 847, 605),
    "urine_V1_V2": (837, 676),
    "urine_serum_V1_V2": (837, 847, 676, 698),
}


def overlap():
    for n in [sum(MAX_BY_DX), 1400, 1500, SCENARIO, 1600, 1700, 1800, 1900, 2000, 2200]:
        for discount in [NON_ALS, 0]:
            m = n-discount
            for k, arr in MATRICES.items():
                d = len(arr)-1
                yield dict(hypothetical_total=n, minimum_other_diagnoses=discount,
                           hypothetical_ALS_ceiling=m, matrices=k,
                           lower=max(0, sum(arr)-d*m), upper=min(arr),
                           max_ALS_ceiling_for_at_least_59=(sum(arr)-59)//d,
                           max_ALS_ceiling_for_at_least_99=(sum(arr)-99)//d)


def specificity(error):
    # Stable threshold and independent validation controls. Distinct from adaptive
    # discovery inference. At a fixed error count the same exact lower bound results.
    n = np.arange(1, 2001, dtype=int)
    for alpha in [0.05, 0.05/8]:
        good = (n > error) & (binom.cdf(error, n, .05) <= alpha)
        first = int(n[good][0])
        lo = float(beta.ppf(alpha, first-error, error+1))
        prev = float(beta.ppf(alpha, first-error-1, error+1))
        assert prev < .95 <= lo
        yield dict(alpha=alpha, false_positives=error, minimum_n=first,
                   lower_at_n=round(lo,9), lower_at_previous_n=round(prev,9))


def power_rows():
    # Test H0: specificity <= 95%. Reject at lower binomial tail <= alpha.
    n = np.arange(1, 5001, dtype=int)
    for alpha in [.05, .05/8]:
        q = binom.ppf(alpha, n, .05).astype(int)
        k = q-(binom.cdf(q, n, .05) > alpha).astype(int)
        assert np.all(binom.cdf(k, n, .05) <= alpha)
        assert np.all(binom.cdf(k+1, n, .05) > alpha)
        for true_sp in [.97, .98, .99, .995]:
            power = binom.cdf(k, n, 1-true_sp)
            for target in [.80, .90]:
                feasible = np.flatnonzero(power >= target)
                first = int(n[feasible[0]]) if len(feasible) else None
                failing = np.flatnonzero(power < target)
                stable = int(n[failing[-1]])+1 if failing[-1] < len(n)-1 else None
                yield dict(alpha=alpha, assumed_true_specificity=true_sp,
                           desired_power=target, first_n=first,
                           first_n_max_errors=(int(k[first-1]) if first else ""),
                           first_n_power=(round(float(power[first-1]),7) if first else ""),
                           n_after_last_dip_through_5000=stable,
                           power_at_90=round(float(power[89]),7),
                           power_at_93=round(float(power[92]),7),
                           power_at_98=round(float(power[97]),7))


def yield_rows(requirements):
    # A probability of usable material is illustrative. No assumed independent
    # losses in the missing-pair bounds, only in this recruitment sensitivity.
    n = np.arange(1, 4001)
    for m in sorted(requirements):
        for label, success in [("160/203",160/203),("90/112",90/112),
                               ("98/112",98/112),("50%",.5),("90%",.9)]:
            p = binom.sf(m-1,n,success)
            first = int(n[np.flatnonzero(p>=.90)[0]])
            yield dict(required_usable=m, illustrative_independent_yield=label,
                       minimum_attempts_for_90pct_chance=first,
                       probability_at_minimum=round(float(p[first-1]),7))


def auc_bounds():
    # Assumptions by source. CReATe did not measure titin in this publication.
    # Unknown excluded case labels. Bounds condition on hypothetical disposals,
    # not evidence that these numbers were actually excluded from Yamada.
    for label, m, n, discord in [
            ("P43_assumed_grid",69,50,82),
            ("Sheffield_raw_n27",97,27,883),
            ("Sheffield_Cr_n27",97,27,596.5),
            ("Sheffield_osm_n27",97,27,751),
            ("Sheffield_raw_n28",97,28,883),
            ("Sheffield_Cr_n28",97,28,596.5),
            ("Sheffield_osm_n28",97,28,751)]:
        base = m*n
        for q in [0,1,2,5,10,14,18]:
            # For fixed q unknown exclusions, allocate to maximize total pair count.
            tot = max((m+d)*(n+q-d) for d in range(q+1))
            yield dict(source=label,cases=m,comparators=n,discordant_pair_equivalents=discord,
                       hypothetical_additional_excluded=q,largest_possible_pair_count=tot,
                       observed_auc=round(1-discord/base,8),
                       worst_complete_auc=round((base-discord)/tot,8),
                       best_complete_auc=round(1-discord/tot,8))


def missing_operating_points():
    # Aggregate step counts in ../titin/results/area.csv from P43.
    widths = [1,1,1,2,1,1,1,3,1,38]
    deficits = [22,13,9,8,7,5,3,2,1,0]
    assert sum(widths)==50 and np.dot(widths,deficits)==82
    hits = [69-d for w,d in zip(widths,deficits) for _ in range(w)]
    hits.append(69)
    for sp in [90,95,98,100]:
        for controls in range(11):
            for cases in [0,1,2,5,10]:
                k = (50+controls)*(100-sp)//100
                # Worst placement: all added controls score above retained cases,
                # all added cases below retained controls. Best placement reverses both.
                worst = 0 if k < controls else hits[k-controls]
                best = hits[k]+cases
                yield dict(target_specificity=sp/100,
                           hypothetical_added_ALS=controls, hypothetical_added_SBMA=cases,
                           max_total_false_positives=k, minimum_true_positives=worst,
                           maximum_true_positives=best,
                           worst_sensitivity=round(worst/(69+cases),8),
                           best_sensitivity=round(best/(69+cases),8))


def main():
    assert NON_ALS == 421 and SCENARIO == 1535
    write("overlap_scenarios", overlap())
    minima = [row for e in range(6) for row in specificity(e)]
    write("specificity_targets", minima)
    power = list(power_rows())
    write("specificity_power", power)
    needs = {r["minimum_n"] for r in minima if r["false_positives"] <= 2}
    needs.update(r["n_after_last_dip_through_5000"] for r in power
                 if r["assumed_true_specificity"] == .99)
    write("yield_sensitivity", yield_rows(needs))
    write("selection_sensitivity", auc_bounds())
    write("missing_operating_points",missing_operating_points())


if __name__ == "__main__":
    main()
