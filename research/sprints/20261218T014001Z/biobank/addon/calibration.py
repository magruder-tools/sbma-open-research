#!/usr/bin/env python3
"""G09 and G10, replay published aggregate arithmetic. No participant records."""
from math import ceil
import numpy as np
from scipy.optimize import brentq
from scipy.stats import beta, poisson


def interval(k, n, prior, mass=0.95):
    """Equal height endpoints with specified posterior mass for interior beta modes."""
    law = beta(k+prior, n-k+prior)
    def balance(tail):
        lo, hi = law.ppf([tail, tail+mass])
        return law.logpdf(lo)-law.logpdf(hi)
    a = brentq(balance, 1e-15, 1-mass-1e-15, xtol=1e-16)
    lo, hi = law.ppf([a, a+mass])
    assert abs(law.cdf(hi)-law.cdf(lo)-mass) < 1e-11
    assert abs(balance(a)) < 1e-9
    return lo, hi, law.ppf((1-mass)/2)


def quebec():
    print('G09  Per 100,000, De Mori et al. Table 2 and sections 2.3.2 and 3.1')
    print('Observed male expansion frequency %.6f, ratio to 4.29 %.6f' %
          (100000/992, 100000/992/4.29))
    for prior in (1, 0.5):
        lo, hi, central = interval(1, 992, prior)
        print('Symmetric beta prior %.1f  HDI %.6f to %.6f  central lower %.6f'
              % (prior, lo*1e5, hi*1e5, central*1e5))
        if prior == 1:
            assert round(lo*1e5, 2) == 4.29
    print('Control, events, alleles, lower q times 200000, 2q(1-q) times 100000, published')
    for name, k, printed in [('ATXN2', 1, 1.94), ('DMPK', 3, 32.64),
                             ('C9orf72', 4, 55.28), ('FGF14', 4, 55.28)]:
        q = interval(k, 2*2184, 1)[0]
        modeled = 2*q*(1-q)*1e5
        print('%s %d 4368 %.6f %.6f %.2f' % (name, k, 2*q*1e5, modeled, printed))
        assert round(modeled, 2) == printed
    female = 1e5*(1/(2*1192))**2
    print('Female AR raw squared frequency %.6f, published 0.018' % female)
    assert round(female, 3) == 0.018
    # One-sided observation probability at a hypothetical fixed comparator, no pooling.
    print('Chance of at least one in 992 at fixed p = 79/199473   %.6f' %
          (1-(1-79/199473)**992))


def geometry(fragment):
    """Counts by number of eligible starts for all fully fitting fragments."""
    r, flank, width = 150, 1000, 69
    region = 2*flank+width
    counts = [0,0,0]
    crossing = [0,0]
    for first in range(region-fragment+1):
        starts = (first, first+fragment-r)
        counts[sum(x < flank or x >= flank+width for x in starts)] += 1
        for i,b in enumerate((flank, flank+width)):
            supports = sum(x+10 <= b <= x+r-10 for x in starts)
            assert supports <= 1
            crossing[i] += supports
    assert counts == [0, 138, region-fragment+1-138]
    assert crossing == [262, 262]
    return counts[1], counts[2], crossing


def depth():
    # Appendix in depth.md distinguishes locus depth, counts and breakpoints.
    r, flank = 150, 1000
    a = 2*flank-r
    threshold = ceil(10*a/r)
    assert threshold == 124
    print('G10  Illustrative counts, 10x gate requires', threshold,'eligible starts')
    print('Reference groups M = 212908, F = 252112, loss minima 13435 and 9')
    forms = {f:geometry(f) for f in range(300,501,50)}
    print('F=350 geometry, one eligible, two eligible, supports at each boundary', forms[350])
    twos = np.arange((threshold-1)//2+1)
    for label,n,d,gate in [('M',212908,15,2), ('F',252112,30,5)]:
        print('Group, depth, withdrawn per-site model, independent flank starts')
        print(label,d,'%.6g %.6g' % (n*poisson.cdf(9,d), n*poisson.cdf(threshold-1,d*a/r)))
        print('Depth, fragment size, expected depth failures, upper bound from breakpoints alone')
        for depth_x in (0.8*d,d,1.2*d):
            rate = depth_x/(2*r)
            for size,(one,two,crossing) in forms.items():
                p = sum(poisson.pmf(twos, rate*two)*poisson.cdf(threshold-1-2*twos, rate*one))
                b = sum(poisson.cdf(gate-1,rate*c) for c in crossing)
                print('%g %d %.8g %.8g' % (depth_x,size,n*p,n*b))


if __name__ == '__main__':
    quebec()
    depth()
