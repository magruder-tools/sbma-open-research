"""Summarize explicit concept mapping; conditional aggregate overlap arithmetic."""
from pathlib import Path
import csv
from decimal import Decimal as D
from collections import Counter
from itertools import combinations
base=Path(__file__).resolve().parent
rows=list(csv.DictReader((base/"theme_mapping.csv").open()))
assert [int(r["theme_no"]) for r in rows]==list(range(1,15))
counts=Counter(r["sbmafrs_class"] for r in rows)
assert set(counts)=={"direct","partial","absent"}
n=len(rows)
out=[]
for k in ("direct","partial","absent"):
    out.append((f"SBMAFRS mapping {k}",counts[k],n,100*counts[k]/n,"Theme counts, not proportion of patient burden"))
out.append(("SBMAFRS direct or partial",counts["direct"]+counts["partial"],n,100*(counts["direct"]+counts["partial"])/n,"Permissive mapping"))
# A second conceptual coder independently returned the same primary classifications.
# Stricter domain-name rubric demotes hands/fingers and communication to partial.
strict=Counter("partial" if int(r["theme_no"]) in (4,13) else r["sbmafrs_class"] for r in rows)
for k in ("direct","partial","absent"):
    out.append((f"Stricter SBMAFRS rubric {k}",strict[k],n,100*strict[k]/n,"Sensitivity to a narrower directness definition"))

hi=sum(r["sbma_hi_named_domain_match"]=="yes" for r in rows)
out.append(("SBMA-HI matching named subscale",hi,n,100*hi/n,"Concept-name correspondence only, not psychometric validation"))
top=[r for r in rows if r["prism_reported_top_prevalence_pct"]]
# Conditional on the exact same response universe, treating published one-decimal
# percentages as nearest-rounded proportions. Unknown denominator/rounding: do not
# imply actual joint patient counts.
bound=[]
fatigue=next(r for r in top if int(r["theme_no"])==2)
p=D(fatigue["prism_reported_top_prevalence_pct"])
for row in top:
    if row is fatigue: continue
    q=D(row["prism_reported_top_prevalence_pct"])
    lower=max(D(0),p+q-D(100)-D("0.10"))
    upper=min(p,q)+D("0.05")
    bound.append((row["theme_paraphrase"],f"{lower:.2f}",f"{upper:.2f}"))
with (base/"coverage_summary.csv").open("w",newline="") as f:
    w=csv.writer(f,lineterminator="\n");w.writerow(["metric","theme_count","denominator","percent_of_themes","interpretation"])
    for metric,c,n,pct,note in out:w.writerow([metric,c,n,f"{pct:.2f}",note])
with (base/"conditional_overlap_bounds.csv").open("w",newline="") as f:
    w=csv.writer(f,lineterminator="\n");w.writerow(["other_theme","conditional_lower_pct","conditional_upper_pct"])
    w.writerows(bound)
print("Coverage:",dict(counts),"HI matched",hi)
for b in bound:print("Fatigue +",b[0],b[1],b[2])
