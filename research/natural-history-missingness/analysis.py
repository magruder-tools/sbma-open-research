#!/usr/bin/env python3
"""Exact-integer bounds using only published SBMAFRS group counts/means.

No individual-level records, reconstruction, model fitting, imputation or clinical recommendations.
Run with Python 3: python3 analysis.py
"""
from pathlib import Path
from fractions import Fraction as F
import csv

HERE = Path(__file__).resolve().parent


def possible_totals(n, printed_mean, decimals, lo, hi):
    # Closed half-unit rounding envelope (conservative even at ties).
    center = F(printed_mean)
    half_unit = F(1, 2 * 10 ** decimals)
    return [s for s in range(n*lo, n*hi+1)
            if center-half_unit <= F(s,n) <= center+half_unit]


def show(value):
    if value is None:
        return ""
    return f"{float(value):.6f}"


def analyze():
    rows = list(csv.DictReader((HERE/"inputs.csv").open()))
    first = rows[0]
    N = int(first["cohort_n"])
    lo,hi = int(first["score_min"]),int(first["score_max"])
    n0 = int(first["available_n"])
    assert n0 == N
    totals0 = possible_totals(n0,first["displayed_mean"],int(first["chart_decimals"]),lo,hi)
    assert len(totals0) == 1, totals0
    baseline = totals0[0]
    results=[]
    for row in rows:
        n = int(row["available_n"])
        m = N-n
        assert (int(row["cohort_n"]),int(row["score_min"]),int(row["score_max"]))==(N,lo,hi)
        totals = possible_totals(n,row["displayed_mean"],int(row["chart_decimals"]),lo,hi)
        assert len(totals)==1, totals
        S=totals[0]
        # Fixed cohort mean change if every unobserved follow-up score were defined.
        full_min=F(S + m*lo - baseline,N)
        full_max=F(S + m*hi - baseline,N)
        # Observed follow-up subset: all baseline scores exist but matched baseline total is unknown.
        paired_baseline_min=max(n*lo,baseline-m*hi)
        paired_baseline_max=min(n*hi,baseline-m*lo)
        paired_min=F(S-paired_baseline_max,n)
        paired_max=F(S-paired_baseline_min,n)
        threshold=F(baseline-S,m) if m else None

        # Independent verification by exact enumeration of all possible *aggregate sums*.
        # No scores for individual people are constructed.
        full_candidates = [F(S+t-baseline,N) for t in range(m*lo,m*hi+1)]
        paired_candidates = [F(S-t,n) for t in range(n*lo,n*hi+1)
                             if m*lo <= baseline-t <= m*hi]
        assert (min(full_candidates),max(full_candidates))==(full_min,full_max)
        assert (min(paired_candidates),max(paired_candidates))==(paired_min,paired_max)
        if m:
            no_decline_sums=[t for t in range(m*lo,m*hi+1) if S+t>=baseline]
            assert (min(no_decline_sums)==baseline-S) if no_decline_sums else (threshold>hi)
        results.append({
            "month":row["month"],"observed_n":n,"unobserved_n":m,
            "published_mean":row["displayed_mean"],"compatible_observed_total":S,
            "exact_observed_mean":show(F(S,n)),
            "hypothetical_full_cohort_change_lower":show(full_min),
            "hypothetical_full_cohort_change_upper":show(full_max),
            "paired_observed_subset_baseline_total_lower":paired_baseline_min,
            "paired_observed_subset_baseline_total_upper":paired_baseline_max,
            "paired_observed_subset_change_lower":show(paired_min),
            "paired_observed_subset_change_upper":show(paired_max),
            "unobserved_mean_needed_for_no_full_cohort_decline":show(threshold),
            "no_decline_mathematically_possible":str(full_max>=0).lower(),
        })
    return results


def main():
    results=analyze()
    with (HERE/"results.csv").open("w",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=results[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(results)
    for row in results:
        print(row["month"],row["observed_n"],row["compatible_observed_total"],
              row["hypothetical_full_cohort_change_lower"],row["hypothetical_full_cohort_change_upper"],
              row["paired_observed_subset_change_lower"],row["paired_observed_subset_change_upper"],
              row["unobserved_mean_needed_for_no_full_cohort_decline"])
    print("All interval formulas agree with exact exhaustive aggregate-sum checks.")

if __name__=="__main__":
    main()
