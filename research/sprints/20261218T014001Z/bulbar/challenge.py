#!/usr/bin/env python3
"""W07 | JASMITT-11DB screening. Aggregate bounds, never individual records.
Inputs: Japanese regulatory file K106, Table 2.7.6.2-4 pp. 61–62.
Supplemental comparison: Banno et al. DOI 10.1002/acn3.425 Table S5.
Run with Python 3.10 or newer. Standard library only.
"""
from itertools import product
from math import ceil, comb, sqrt

# Each triple is future active, future placebo, combined. The observations are
# pre-dose. Columns are n, 10 * mean, 100 * SD, maximum. All minima are 1.
ROWS = {
    "count_single": [(42,14,63,4), (42,14,66,4), (84,14,64,4)],
    "count_10": [(42,16,69,4), (42,17,69,3), (84,17,69,4)],
    "PAS_single": [(42,12,61,3), (42,10,0,1), (84,11,44,3)],
    "PAS_10": [(42,14,85,5), (42,13,64,3), (84,13,75,5)],
}
# First- then end-of-sequence percentage scores. Combined means, SDs.
RESIDUE = {
    "initial": (11.96, 15.298, 7.55, 9.321),
    "sequence": (9.17, 12.898, 5.00, 5.330),
}


def spread(xs):
    return (min(xs), max(xs))


def overlap(n, a, b):
    """Lower bound with at least a and b meeting two conditions among n."""
    return max(0, a + b - n)


def grid_histograms(level, units_left, n, largest=True):
    """Histograms of n scores. Bin j means 1 + j/grid. Both extrema observed."""
    if level == 0:
        if n >= 1:
            yield (n,)
        return
    for k in range(int(largest), min(n-1, units_left//level)+1):
        for rest in grid_histograms(level-1, units_left-level*k, n-k, False):
            yield rest + (k,)


def consistent(h, row, grid):
    """Check ordinary display rounding with both boundary ties allowed.
    Integer products avoid floating-point boundary errors. Sample SD.
    """
    n, mean10, sd100, _ = row
    u = sum(j*c for j,c in enumerate(h))
    v = sum(j*j*c for j,c in enumerate(h))
    if abs(20*u - (2*mean10-20)*grid*n) > grid*n:
        return False
    d = n * (n-1) * grid**2
    value = (n*v-u*u)*200**2
    return max(0, 2*sd100-1)**2*d <= value <= (2*sd100+1)**2*d


def quartile_checks(h, key, grid):
    """Necessary conditions from medians and a one-rank relaxed PAS Q3."""
    n = sum(h)
    med = 2 if key == "count_10" else 1
    def at(k):
        r = 0
        for j,c in enumerate(h):
            r += c
            if r >= k:
                return 1+j/grid
    if (at(n//2) + at(n//2+1))/2 != med:
        return False
    if key.startswith("PAS") and h[0] < int(.75*n)-1:
        return False
    return True


def feasible(key, grid=1, use_pooled=True):
    rows = ROWS[key]
    options = []
    for row in rows[:2]:
        n, m10, _, top = row
        maxunits = (2*m10+1-20)*grid*n // 20
        fits = []
        for h in grid_histograms((top-1)*grid, maxunits, n):
            if consistent(h, row, grid) and quartile_checks(h,key,grid):
                fits.append(h+(0,)*((rows[-1][3]-top)*grid))
        options.append(fits)
    out = []
    for a,b in product(*options):
        h = tuple(i+j for i,j in zip(a,b))
        if not use_pooled or (consistent(h, rows[-1], grid) and quartile_checks(h,key,grid)):
            out.append((a,b,h))
    assert out
    return out


def elevated(options, arm=2):
    return sorted({sum(r[arm][1:]) for r in options})


def paired_p(a, b, same):
    # Exact two-sided binomial McNemar test under a symmetric-discordance null.
    n = a+b-2*same
    k = min(a,b)-same
    return min(1, 2*sum(comb(n,i) for i in range(k+1))/2**n)


def report_grid(name, grid, pooled):
    sm = feasible(name+"_single", grid, pooled)
    lg = feasible(name+"_10", grid, pooled)
    a,b = elevated(sm), elevated(lg)
    print(name, "grid step", 1/grid, "pooled checks", pooled)
    print(" >1 on single vs 10 mL, ranges across histograms:", spread(a), spread(b))
    bound = sum(max(0, min(elevated(lg,i))-max(elevated(sm,i))) for i in (0,1))
    print(" minimum newly >1 from arm margins:", bound)
    # Upper bound over all couplings per arm, conditioning on neither arm being special.
    # Maximizing the exact probability for fixed margins uses maximal discordance.
    candidates = []
    for x,y in product(sm,lg):
        s = sum(x[2][1:])
        t = sum(y[2][1:])
        same_min = sum(max(0,sum(x[i][1:])+sum(y[i][1:])-42) for i in (0,1))
        candidates.append(paired_p(s,t,same_min))
    print(f" largest nominal exact paired P at maximal discordance: {max(candidates):.5f}")
    return a,b


def main():
    n = 84
    # Q3 at 10 mL was 10.00 initially and 5.00 at the end of the sequence.
    # Lower quartile count 62 = one rank less than floor(.75*n) as a stress test.
    # Median 2.0 at 10 mL implies at least 42 observations above 1.
    for low in (63,62):
        print("Q3 lower count",low,"joint lower bound for each low score with count >1:",overlap(n,low,n//2))

    # Early subgroup only. Table K100 printed p.33, under 10 years since weakness onset.
    print("Within 68/84 early, lower bound on joint 10 mL result:",overlap(84,20,68))
    # Placebo subset: small challenge min=max=1. For the 10 mL score,
    # Y=PAS-1 in [0,2], mean d in [0.25,0.35], sample SD in [0.635,0.645].
    # Cauchy-Schwarz and sum(Y^2-Y) <= 2 * count(Y>1), respectively.
    size = 42
    k1 = ceil((size*.25)**2/((size-1)*.645**2+size*.25**2))
    excess = (size-1)*.635**2 + size*(.35**2-.35)
    k2 = ceil(excess/2)
    print("Without a score grid, placebo 10 mL lower bounds for PAS >1 and >2:", k1,k2)
    print("If maximum 3 was rounded from up to 3.5, PAS >2 lower bound:",ceil(excess/(2.5*1.5)))
    # At the three-administration method mean 1.1, SD 0.23, min 1, max 2.
    print("Without a score grid, placebo three-administration PAS >1 lower bound:",
          ceil((size*.05)**2/((size-1)*.235**2+size*.05**2)))

    a,b = report_grid("count",1,True)
    assert spread(a)==(27,30) and spread(b)==(46,46)
    print("Integer-count joint bound at 10 mL with 62 low scores:",overlap(84,62,min(b)))
    report_grid("count",1,False)
    report_grid("PAS",1,True)
    report_grid("PAS",2,True)
    # The sequence score is assumed unchanged when count == 1 for this illustration.
    print("Conditional initial minus final points per repeater, ignoring rounding")
    print("small:",spread([round(84*(11.96-9.17)/r,3) for r in a]),"10 mL:",round(84*(7.55-5.00)/b[0],3))

    # Scenario only, if percentages refer linearly to the full 3/10 mL doses.
    # The bounds on nominal paired t interval width allow correlations [-1,1].
    t83 = 1.989
    for lab,(m3,s3,m10,s10) in RESIDUE.items():
        for units,f3,f10 in (("points",1,1), ("mL-equivalent",.03,.10)):
            diff = f10*m10-f3*m3
            width = t83*(f3*s3+f10*s10)/sqrt(n)
            print(f"{lab} {units}: {f3*m3:.4f} -> {f10*m10:.4f} | difference {diff:+.4f}"
                  f" | widest nominal paired 95% interval {diff-width:.4f} to {diff+width:.4f}")
    for label,x,y in [("initial",11.4,18.5),("sequence",8.7,6.8)]:
        print(f"Banno S5 {label}: {x:.1f}% -> {y:.1f}%, {x*.03:.3f} -> {y*.10:.3f} mL-equivalent")


if __name__ == "__main__":
    main()
