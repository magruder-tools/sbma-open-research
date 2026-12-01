#!/usr/bin/env python3
"""CO-17: Reproduce a rounded-aggregate consistency audit of Inagaki et al.
Scientific Reports 2022;12:17443, Table 2. Python 3 standard library only.
Assumptions: SE=SD(change)/sqrt(n); SRM=abs(mean change)/SD(change);
means from the identical paired observations. Conservative closed rounding
intervals are used throughout (including both tie boundaries).
"""
from pathlib import Path
from decimal import Decimal, getcontext
import csv

getcontext().prec = 32
D = Decimal
here = Path(__file__).resolve().parent

def bounds(x):
    x = D(x)
    eps = D(5).scaleb(x.as_tuple().exponent - 1)
    return x - eps, x + eps

def abs_bounds(x):
    lo, hi = bounds(x)
    return min(abs(lo),abs(hi)) if lo*hi>0 else D(0), max(abs(lo),abs(hi))

def overlap(a,b):
    return max(a[0],b[0]) <= min(a[1],b[1])

def f(x):
    return str(x.quantize(D("0.0001")))

rows = list(csv.DictReader((here/"inputs.csv").open(newline="",encoding="utf-8")))
results = []
common = None
for r in rows:
    n_reported = int(r["reported_group_n"])
    m, se, s = abs(D(r["mean_change"])),D(r["SE"]),D(r["SRM"])
    ml,mh = abs_bounds(r["mean_change"])
    sel,seh = bounds(r["SE"])
    sl,sh = bounds(r["SRM"])
    n_center = (m/se/s)**2
    nlo,nhi = (ml/seh/sh)**2,(mh/sel/sl)**2
    # n must be a positive integer, bounded by stated cohort count
    admissible = set(n for n in range(1,n_reported+1) if nlo <= n <= nhi)
    common = admissible if common is None else common.intersection(admissible)
    b = bounds(r["baseline_mean"])
    a = bounds(r["followup_mean"])
    change_from_means = (a[0]-b[1],a[1]-b[0])
    change = bounds(r["mean_change"])
    results.append({
        "measure":r["measure"],"implied_n_center":f(n_center),"implied_n_low":f(nlo),"implied_n_high":f(nhi),
        "compatible_integers_at_most_reported":"/".join(map(str,sorted(admissible))),
        "reported_n_compatible":str(n_reported in admissible),
        "srm_center_if_n_reported":f(m/se/D(n_reported).sqrt()),
        "followup_minus_baseline_low":f(change_from_means[0]),
        "followup_minus_baseline_high":f(change_from_means[1]),
        "reported_change_low":f(change[0]),"reported_change_high":f(change[1]),
        "paired_mean_identity_compatible":str(overlap(change_from_means,change))})
with (here/"results.csv").open("w",encoding="utf-8",newline="") as fp:
    w = csv.DictWriter(fp, fieldnames=list(results[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(results)
print("Common compatible n:", sorted(common))
print("Rows compatible with reported n=54:", sum(r["reported_n_compatible"]=="True" for r in results))
print("Paired mean identity incompatible rows:", [r["measure"] for r in results if r["paired_mean_identity_compatible"]=="False"])
srms = {r["measure"]:D(r["SRM"]) for r in rows}
for other in ["SBMAFRS","ALSFRS-R","walking_kmh"]:
    # sample-size ratio for equal fractional slowing, common independent-arm
    # normal approximation, equal variances per arm, no other adjustments
    ratio = (srms[other]/srms["SBMAFC"])**2
    print(f"Illustrative N(SBMAFC)/N({other}) = {ratio:.4f}")
