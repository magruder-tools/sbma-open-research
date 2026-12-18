#!/usr/bin/env python3
"""W01. Conditional reconstructions from published aggregate counts and bar readings."""
from math import ceil, comb, sqrt
from statistics import NormalDist

Z = NormalDist().inv_cdf(.975)


def wilson(k, n):
    d = n + Z**2
    mean = (k + .5*Z**2) / d
    radius = Z * sqrt(k*(n-k)/n + Z**2/4) / d
    return max(0, mean - radius), min(1, mean + radius)


def fisher(a, n, b, m):
    # Two-sided conditional Fisher probability, comparing integer numerators.
    k = a+b
    weights = [comb(n, i)*comb(m, k-i) for i in range(n+1) if 0 <= k-i <= m]
    obs = comb(n, a)*comb(m, b)
    assert sum(weights) == comb(n+m, k)
    return sum(w for w in weights if w <= obs) / sum(weights)


def moment_min(n, upper, mean, sd, tol, t=10):
    # E[(X-t)(X-U)]/(t*U) <= P(X < t) on [0,U].
    # Minimize the quadratic over the assumed mean range and use the lowest SD.
    x = min(max((t + upper)/2, mean-tol), mean+tol)
    variance = (n-1)/n * max(0, sd-tol)**2
    return max(0, ceil(n * (variance + (x-t)*(x-upper)) / (t*upper) - 1e-12))


def main():
    # Hashizume 2017 Fig 5B,C, ordered (label positive, label negative)
    full = (25, 86)
    retained = (18, 81)
    high = tuple(f-r for f,r in zip(full,retained))
    a,n = high[0], sum(high)
    b,m = retained[0], sum(retained)
    assert n+m == 111
    print("Figure 5 conditional table and Wilson 95% intervals")
    for name,k,total in [(">50",a,n), ("<=50",b,m), (">50 among positives",a,a+b)]:
        lo, hi = wilson(k, total)
        print(f"{name}: {k}/{total} = {k/total:.4f} ({lo:.4f}, {hi:.4f})")
    # Newcombe method 10, independent Wilson endpoints without continuity correction
    l1,h1 = wilson(a,n)
    l2,h2 = wilson(b,m)
    x,y = a/n, b/m
    delta = x-y
    low = delta - sqrt((x-l1)**2 + (h2-y)**2)
    high_ci = delta + sqrt((h1-x)**2 + (y-l2)**2)
    print(f"Difference = {delta:.4f} ({low:.4f}, {high_ci:.4f}), ratio = {x/y:.4f}")
    print(f"Nominal Fisher two-sided P = {fisher(a,n,b,m):.6f}")
    # Fig 2C. Approximate counts from histogram positions, not raw data.
    pas = {1:86, 1.5:7, 2:10, 2.5:2, 3:3, 4:1, 5:1, 5.5:1}
    count = sum(pas.values())
    mean = sum(k*v for k,v in pas.items()) / count
    sd = sqrt(sum((k-mean)**2 * v for k,v in pas.items()) / (count-1))
    assert (count, round(mean,1), round(sd,1)) == (111,1.3,.8)
    print(f"Fig 2C approximate histogram n = {count}, mean = {mean:.4f}, SD = {sd:.4f}")
    print("Scenario if the 7 scores of 1.5 count as negative. k is number among >50 group.")
    for k in range(pas[1.5]+1):
        positives_a, positives_b = a-k,b-pas[1.5]+k
        print(f"k={k}  {positives_a}/{n} vs {positives_b}/{m}  difference={positives_a/n-positives_b/m:+.4f}")
    # Figs 5A and 5C. Visual centers rounded to 0.1, error-bar interpretation conditional.
    print("Conditional lower bound on positive labels with <10% pharyngeal residue")
    print("tolerance (points)  initial from 5C (/25)  end of sequence from 5A (/25)")
    for tol in (.5,1,2):
        print(tol, moment_min(18,50,10.0,9.7,tol), moment_min(25,55,12.2,15.2,tol))


if __name__ == "__main__":
    main()
