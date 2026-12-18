"""Test rounded group moments from Benatar et al. 2024 Tables 1, 2 and eTables 1, 2.
Only group counts and published group means and SD are used.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import csv

HERE = Path(__file__).resolve().parent


def interval(text, scale=F(1)):
    digits = len(text.partition(".")[2])
    radius = scale * F(1, 2 * 10**digits)
    return F(text) - radius, F(text) + radius


def feasible(row, group, second_count, scale=F(1), ddof=1, means_only=False):
    n = int(row["baseline_n"])
    b = second_count
    a = n-b
    if min(a, b) <= ddof:
        return False
    x, y = ("female", "male") if group == "male" else ("C9neg", "C9pos")
    u, v, t = [interval(row[z+"_mean"], scale) for z in (x, y, "overall")]
    # A group mean x and mean difference d must satisfy three intervals
    # x in u, x in v-d, x in t-b*d/n. All lower bounds must be <= all uppers.
    lines = [(u, F(0)), (v, F(1)), (t, F(b,n))]
    dlo, dhi = v[0]-u[1], v[1]-u[0]
    for ((lower, _), c), ((_, upper), e) in product(lines, repeat=2):
        # lower - c*d <= upper - e*d
        if e > c:
            dhi = min(dhi, (upper-lower)/(e-c))
        if e < c:
            dlo = max(dlo, (upper-lower)/(e-c))
    if dlo > dhi or means_only:
        return dlo <= dhi
    d2 = ((0 if dlo <= 0 <= dhi else min(dlo**2, dhi**2)), max(dlo**2, dhi**2))
    su, sv, st = [interval(row[z+"_sd"], scale) for z in (x, y, "overall")]
    # Sharp for the stated group moments, ignoring unmodeled quartiles, ranges, etc.
    lo, hi = [((a-ddof)*su[i]**2 + (b-ddof)*sv[i]**2 + F(a*b,n)*d2[i])/(n-ddof)
              for i in (0, 1)]
    return hi >= st[0]**2 and lo <= st[1]**2


def allowed(row, group, **params):
    n = int(row["baseline_n"])
    # Only the total and broad group sizes from Table 1 used for filtering
    total = 203
    margin = 112 if group=="male" else 20
    return [b for b in range(max(2,n-total+margin), min(n-2,margin)+1)
            if feasible(row, group, b, **params)]


def main():
    rows = list(csv.DictReader((HERE/"moment_inputs.csv").open()))
    fields = ["marker","stratum","baseline_n","test","count_min","count_max","number_of_counts"]
    with (HERE/"moment_bounds.csv").open("w", newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            for group in ("male","C9pos"):
                for method, params in [("means_only",dict(means_only=True)),
                                       ("sample_SD",{}), ("population_SD",dict(ddof=0)),
                                       ("double_rounding_radius",dict(scale=F(2))),
                                       ("fourfold_rounding_radius",dict(scale=F(4)))]:
                    vals = allowed(row, group, **params)
                    writer.writerow([row["marker"],group,row["baseline_n"],method,
                                     min(vals,default=""),max(vals,default=""),len(vals)])
                    if row["baseline_n"] == "160":
                        print(row["marker"],group,method,vals)
                    elif not vals:
                        print("Control did not match",row["marker"],group,method)

if __name__=="__main__":
    main()
