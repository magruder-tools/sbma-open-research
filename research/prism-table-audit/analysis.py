"""Audit PRISM-SBMA printed count/percent pairs. Python 3 standard library."""
import csv
from collections import defaultdict
from decimal import Decimal as D
from pathlib import Path
root = Path(__file__).resolve().parent
rows = list(csv.DictReader((root / "rows.csv").open()))
out = []
candidates = defaultdict(list)
for row in rows:
    n = int(row["count"])
    p = D(row["printed_pct"])
    lo, hi = int(row["denominator_min"]), int(row["denominator_max"])
    unit = D(1).scaleb(p.as_tuple().exponent)
    denoms = range(lo, hi+1)
    round_ok = [d for d in denoms if p-unit/2 <= D(100*n)/d < p+unit/2]
    trunc_ok = [d for d in denoms if p <= D(100*n)/d < p+unit]
    ok = set(round_ok) | set(trunc_ok)
    out.append({**row, "implied_pct_min": f"{D(100*n)/hi:.4f}", "implied_pct_max": f"{D(100*n)/lo:.4f}", "rounding_denominators": "|".join(map(str, round_ok)), "truncation_denominators": "|".join(map(str,trunc_ok)), "flag": "INCOMPATIBLE" if not ok else "compatible"})
    if ok:
        candidates[(row["table"],row["block"])].append(ok)
with (root/"audit.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0])); w.writeheader(); w.writerows(out)
for r in out:
    if r["flag"] == "INCOMPATIBLE":
        print(r["table"],r["block"],r["category"],r["count"],r["printed_pct"],r["implied_pct_min"],r["implied_pct_max"],sep=" | ")
print(f"{len(out)} tested rows; {sum(r['flag']=='INCOMPATIBLE' for r in out)} incompatible")
for block, sets in candidates.items():
    print(*block, "shared compatible denominators (excluding individually flagged rows):", sorted(set.intersection(*sets)))
print("Two printed assisted breathing categories: 24/231 =", f"{100*24/231:.2f}%", "; enrolled bounds", f"{100*24/232:.2f}%–{100*25/232:.2f}%")
