"""G11. Integer tests for reciprocal Wilson score intervals and aggregate provenance."""
import csv
from math import sqrt
from pathlib import Path
from statistics import NormalDist


def bounds(d, a, tol):
    return (1+(d-1-tol)**2/(a-1+tol), 1+(d-1+tol)**2/(a-1-tol))


def fails(d, a, b, tol):
    # Integer arithmetic using twice the reciprocal endpoints.
    t = round(2*tol)
    assert t == 2*tol
    x, y, z = 2*(d-1), 2*(a-1), 2*(b-1)
    return ((x-t)**2 > (y+t)*(z+t)) or ((x+t)**2 < (y-t)*(z-t))


def scan():
    src = Path(__file__).with_name('reciprocals.tsv')
    with src.open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    print('Sulkava Fig 1, finite intervals', len(rows))
    for tol in (.5, 1.0):
        bad = []
        for r in rows:
            d, a, b = (int(r[k]) for k in 'DAB')
            if fails(d,a,b,tol):
                bad.append((r['gene'], r['study']))
                print('Tolerance %.1f  %s %s  printed B %d  implied range %.3f to %.3f' %
                      (tol,r['gene'],r['study'],b,*bounds(d,a,tol)))
        print('Pass necessary condition', len(rows)-len(bad))
        assert len(rows)==43 and bad==[('AR','G'),('RFC1','I')]


def wilson(k,n,z=1.96):
    p = k/n
    correction = z*z/(2*n)
    divisor = 1+z*z/n
    center = (p+correction)/divisor
    width = z*sqrt((p*(1-p)+correction/2)/n)/divisor
    return center-width, center+width, p-correction-width, p+correction+width


def verify():
    print('Point and conventional Wilson reciprocal lower/upper, z = 1.96')
    for label,k,n in [('Tang family units',1,8784),('Gardiner conditional example',1,6236),
                      ('Ibanez AR',13,33290),('Pounraja AR',79,199473),
                      ('Ibanez RFC1',48,34189),('Ibanez ATN1',1,82169)]:
        lo, hi, literal_lo, literal_hi = wilson(k,n)
        print('%s  %.3f (%.3f to %.3f)' % (label,n/k,1/hi,1/lo))
        if label.startswith('Ibanez'):
            if literal_lo <= 0:
                print('   Printed method returns a nonpositive probability %.10f' % literal_lo)
            else:
                print('   Printed method reciprocals %.3f to %.3f' % (1/literal_hi,1/literal_lo))
    # Verify rounded confidence limits without assuming event count.
    print('STRchive XY_AR inverse check, standard 95% Wilson interval')
    matches = []
    for n in range(1, 100001):
        k = round(n*0.047659899/100)
        if round(100*k/n,9)!=0.047659899:
            continue
        lo, hi = wilson(k,n,NormalDist().inv_cdf(.975))[:2]
        if round(100*lo,9)==0.020359124 and round(100*hi,6)==0.111529:
            matches.append((k,n))
    assert matches == [(5,10491)]
    print('Integer matches for 1 <= n <= 100000', matches)
    print('Older script percentage and published S7 percentage')
    print('100K GP   %.9f  %.9f' % (100*2/(15449+18),100*3/15466))
    print('TOPMed    %.9f  %.9f' % (100*10/(17996+12),100*10/17824))
    assert 15466 + 17824 == 33290 and 3 + 10 == 13


if __name__=='__main__':
    scan()
    verify()
