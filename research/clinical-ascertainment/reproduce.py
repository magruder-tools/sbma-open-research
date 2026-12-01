#!/usr/bin/env python3
"""Reproduce descriptive aggregate-set calculations; Python 3 standard library only."""
import csv
import math
from pathlib import Path
from decimal import Decimal, ROUND_HALF_UP

base = Path(__file__).resolve().parent
with (base / "inputs.csv").open(newline="", encoding="utf-8") as f:
    rows = {(r["dataset"], r["measure"]): r for r in csv.DictReader(f)}

def val(d, m):
    return int(rows[(d, m)]["value"])

def denom(d, m):
    return int(rows[(d, m)]["n"])

def pct(a, b):
    return 100 * a / b

def bounds_intersection(a, b, n):
    return max(0, a + b - n), min(a, b)

def wilson(k, n, z=1.95996398454):
    p = k / n
    d = 1 + z*z/n
    c = (p + z*z/(2*n))/d
    h = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n))/d
    return c-h, c+h

out = []
def add(label, value):
    out.append((label, value))

d = "guber2017_B"
n = denom(d, "ultrasound_positive")
u, m, union, alt = [val(d, x) for x in ("ultrasound_positive", "mrs_positive", "either_imaging_positive", "alt_elevated")]
both = u + m - union
u_only, m_only, neither = u-both, m-both, n-union
assert min(both, u_only, m_only, neither)>=0
assert both+u_only+m_only+neither==n
add("group_B_both_positive", both)
add("group_B_ultrasound_only", u_only)
add("group_B_mrs_only", m_only)
add("group_B_both_negative", neither)
add("group_B_discordant_pct", pct(u_only+m_only,n))
po = (both+neither)/n
pe = (u*m + (n-u)*(n-m)) / (n*n)
add("group_B_observed_agreement", po)
add("group_B_expected_agreement", pe)
add("group_B_cohen_kappa", (po-pe)/(1-pe))
add("group_B_positive_agreement", (2*both)/(u+m))
add("group_B_negative_agreement", 2*neither/(2*n-u-m))
normal_alt = n-alt
lo, hi = bounds_intersection(normal_alt, union, n)
add("group_B_nonelevated_ALT_imaging_positive_lower_count", lo)
add("group_B_nonelevated_ALT_imaging_positive_upper_count", hi)
add("group_B_nonelevated_ALT_imaging_positive_lower_pct_of_normal_ALT", pct(lo,normal_alt))
add("group_B_nonelevated_ALT_imaging_positive_upper_pct_of_normal_ALT", pct(hi,normal_alt))
lo2, hi2 = bounds_intersection(normal_alt, m, n)
add("group_B_nonelevated_ALT_MRS_positive_lower_count", lo2)
add("group_B_nonelevated_ALT_MRS_positive_upper_count", hi2)
c = "guber2017_B_male_controls"
cu, cm = val(c,"ultrasound_positive"), val(c,"mrs_positive")
cn = denom(c,"ultrasound_positive")
# No joint control count is reported in the cited table/results.
clo, chi = max(cu,cm), min(cn,cu+cm)
add("group_B_male_control_either_positive_lower_count", clo)
add("group_B_male_control_either_positive_upper_count", chi)
add("group_B_either_positive_unadjusted_prevalence_ratio_lower", (union/n)/(chi/cn))
add("group_B_either_positive_unadjusted_prevalence_ratio_upper", (union/n)/(clo/cn))

d = "querin2016"
n = denom(d,"total_cholesterol_high")
tc, hdl, overlap, ldl, tg = [val(d,x) for x in ("total_cholesterol_high","hdl_low","total_cholesterol_high_and_hdl_low","ldl_high","triglycerides_high")]
either = tc + hdl - overlap
add("querin_tc_or_hdl_count", either)
add("querin_tc_or_hdl_pct", pct(either,n))
add("querin_tc_only", tc-overlap)
add("querin_hdl_only", hdl-overlap)
add("querin_both", overlap)
add("querin_neither_tc_nor_hdl", n-either)
add("querin_any_four_lipids_lower_count", max(either,ldl,tg))
add("querin_any_four_lipids_upper_count", min(n,either+ldl+tg))
# Assuming the conference percentage uses the full stated denominator and rounds half-up.
r = rows[("park2023_EAN","e78_percent")]
kn, shown = int(r["n"]), Decimal(r["value"])
matching_counts = [k for k in range(kn+1) if (Decimal(100*k)/kn).quantize(Decimal("0.1"),rounding=ROUND_HALF_UP) == shown]
assert len(matching_counts)==1
add("park_e78_implied_count_conditional_on_denominator_and_rounding", matching_counts[0])
add("park_e78_implied_pct", pct(matching_counts[0],kn))

d = "francini2018"
positive = val(d,"ultrasound_positive")
tested = val(d,"ultrasound_tested")
N = denom(d,"ultrasound_tested")
untested = N-tested
add("francini_ultrasound_observed_pct", pct(positive,tested))
wl, wh = wilson(positive,tested)
add("francini_subset_wilson95_lower_pct", 100*wl)
add("francini_subset_wilson95_upper_pct", 100*wh)
add("francini_full_cohort_logical_lower_count", positive)
add("francini_full_cohort_logical_upper_count", positive+untested)
add("francini_full_cohort_logical_lower_pct", pct(positive,N))
add("francini_full_cohort_logical_upper_pct", pct(positive+untested,N))
g1,g2,g3 = [val(d,f"grade{i}") for i in (1,2,3)]
assert g1+g2+g3==positive
add("francini_prose_grades0_1", tested-positive+g1)
add("francini_prose_grades2_3", g2+g3)
add("francini_table2_grades0_1", val(d,"table2_grades0_1"))
add("francini_table2_grades2_3", val(d,"table2_grades2_3"))
assert (tested-positive+g1,g2+g3)!=(val(d,"table2_grades0_1"),val(d,"table2_grades2_3"))

with (base/"results.csv").open("w",newline="",encoding="utf-8") as f:
    w=csv.writer(f)
    w.writerow(["derived_measure","value"])
    w.writerows((name, f"{value:.8g}" if isinstance(value,float) else value) for name,value in out)
for name, value in out:
    print(f"{name}: {value:.8g}" if isinstance(value,float) else f"{name}: {value}")
