"""Recompute descriptive quantities from Mano et al. 2012 Tables 3 and 5.
All inputs are public, published human aggregate summaries; no patient records.
Uses standard-library Python only. Does not re-fit a clinical model.
"""
from pathlib import Path
import csv
from math import atanh, tanh, sqrt
from statistics import NormalDist

P = Path(__file__).resolve().parent


def read(name):
    with (P / name).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def write(name, fields, rows):
    with (P / name).open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


table = read("table5_reported.csv")
visits = read("table3_urinary_ratio.csv")
assert len(table) == 15 and {int(x["n"]) for x in table} == {30}
assert len(visits) == 5 and {int(x["n"]) for x in visits} == {30}

families = {
    "five baseline-to-outcome correlations": [x for x in table if x["biomarker_summary"] == "baseline"],
    "ten change-to-outcome correlations": [x for x in table if x["biomarker_summary"] != "baseline"],
    "all fifteen Table 5 correlations": table,
}
summaries = []
for label, rows in families.items():
    pvals = [float(x["reported_p"]) for x in rows]
    adjusted = [min(1, len(rows) * p) for p in pvals]
    summaries.append({
        "family": label,
        "m": len(rows),
        "lowest_reported_p": f"{min(pvals):.3f}",
        "nominal_p_below_0_05": sum(p < 0.05 for p in pvals),
        "lowest_bonferroni_p_from_reported": f"{min(adjusted):.3f}",
        "bonferroni_p_below_0_05": sum(p < 0.05 for p in adjusted),
    })
write("multiplicity_summary.csv", list(summaries[0]), summaries)

walking = []
for x in table:
    if not x["reported_r_for_walking"]:
        continue
    r = float(x["reported_r_for_walking"])
    p = float(x["reported_p"])
    n = int(x["n"])
    z = atanh(r)
    halfwidth = NormalDist().inv_cdf(.975) / sqrt(n - 3)
    walking.append({
        "biomarker_summary": x["biomarker_summary"],
        "n": n,
        "reported_r": f"{r:.3f}",
        "reported_p": f"{p:.3f}",
        "r_squared_descriptive": f"{r*r:.6f}",
        "fisher_approx_95ci_low": f"{tanh(z-halfwidth):.6f}",
        "fisher_approx_95ci_high": f"{tanh(z+halfwidth):.6f}",
        "pass_both_p_and_abs_r_gt_0_4": str(p < .05 and abs(r) > .4),
    })
write("walking_correlations.csv", list(walking[0]), walking)

baseline = float(visits[0]["reported_mean_ng_per_mg_creatinine"])
profile = []
previous = None
for row in visits:
    mean = float(row["reported_mean_ng_per_mg_creatinine"])
    profile.append({
        "months": row["months"],
        "n": row["n"],
        "reported_mean_ng_per_mg_creatinine": row["reported_mean_ng_per_mg_creatinine"],
        "percent_difference_of_means_vs_baseline": f"{100*(mean/baseline-1):.3f}",
        "mean_difference_from_previous_visit": "" if previous is None else f"{mean-previous:.3f}",
    })
    previous = mean
write("urinary_mean_profile.csv", list(profile[0]), profile)
assert len(walking) == 3
assert all(x["bonferroni_p_below_0_05"] == 0 for x in summaries)
assert all(x["pass_both_p_and_abs_r_gt_0_4"] == "False" for x in walking)
print("Three artifact CSVs regenerated from Mano et al. 2012 aggregate reports.")
