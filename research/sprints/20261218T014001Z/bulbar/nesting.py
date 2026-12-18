#!/usr/bin/env python3
"""W09 | Are subgroup totals compatible with simply dropping observations?
Public aggregate summaries from PMDA. See nesting.md. Python 3.10+, stdlib.
No individual observations, fitted scores or source images.
"""
from dataclasses import dataclass
from math import sqrt

# A leuprorelin, P placebo. Values in percentage points.
# X initial-swallow residue at baseline. Y same measurement at end.
# D = Y-X. Columns: n, X mean, SD, Y mean, SD, D mean, SD.
# K105 Tables 2.7.6.1-8 (p.16) and 2.7.6.1-6 (p.15).
FULL = {
    'A': (98,20.30,27.077,15.22,20.374,-5.08,20.959),
    'P': (96,18.65,26.641,18.83,24.555,.18,18.152),
}
KEPT = {
    'A': (79,9.17,10.370,8.16,7.353,-1.01,8.933),
    'P': (77,7.77,8.283,8.03,7.182,.25,7.161),
}
# K107 Table 2.7.6.3-4 (p.111). X at baseline, n, mean and SD.
BASE = {'A': (98,20.30,27.077), 'P': (97,18.56,26.516)}
LOW = {'A': (83,10.05,11.230), 'P': (82,8.18,9.052)}
# K101 Table 2.7.3.3-17 (p.43), X in <5, 5 to <20, >=20.
BINS = {
    'A': [(27,1.80,.912,4.24,3.409,2.44,3.194),
          (41,7.83,3.299,9.18,9.510,1.35,9.187),
          (30,54,26.891,33.37,27.366,-20.63,31.342)],
    'P': [(33,2.06,1.059,5.12,8.527,3.06,8.456),
          (38,7.83,3.030,13.86,13.961,6.03,13.278),
          (25,57,26.418,44.50,31.705,-12.50,26.536)],
}
# K101 Table 2.7.3.3-33 (p.63). Week 48, n, Y and D means.
FIXED = {'A': (96,15.28,-5.18), 'P': (95,18.99,.25)}


@dataclass(frozen=True)
class Band:
    lo: float
    hi: float

    @staticmethod
    def coerce(x):
        return x if isinstance(x,Band) else Band(x,x)

    def __add__(self,other):
        o = self.coerce(other)
        return Band(self.lo+o.lo,self.hi+o.hi)

    __radd__ = __add__

    def __neg__(self):
        return Band(-self.hi,-self.lo)

    def __sub__(self,other):
        return self + (-other)

    def __rsub__(self,other):
        return -self + other

    def __mul__(self,other):
        o = self.coerce(other)
        v = [a*b for a in (self.lo,self.hi) for b in (o.lo,o.hi)]
        return Band(min(v),max(v))

    __rmul__ = __mul__

    def __truediv__(self,other):
        o = self.coerce(other)
        assert o.lo > 0
        return self*Band(1/o.hi,1/o.lo)

    def square(self):
        return Band(0 if self.lo*self.hi <= 0 else min(self.lo**2,self.hi**2),
                    max(self.lo**2,self.hi**2))

    def __str__(self):
        return f'[{self.lo:.5f}, {self.hi:.5f}]'


def near(m,half=.005):
    return Band(m-half,m+half)


def sums(row,j=1,pop=False):
    # j=1 baseline, j=3 end, j=5 change. Rounding limits included.
    n = row[0]
    m,s = near(row[j]),near(row[j+1],.0005)
    return n*m, n*m.square() + (n-int(not pop))*s.square()


def check_bins():
    # Recombine each set of three strata. These are necessary checks only.
    for k in FULL:
        assert sum(b[0] for b in BINS[k])==FULL[k][0]
        for j in (1,3,5):
            all1,all2 = sums(FULL[k],j)
            p1,p2 = (sum(z) for z in zip(*(sums(r,j) for r in BINS[k])))
            assert (all1-p1).lo<=0<=(all1-p1).hi
            assert (all2-p2).lo<=0<=(all2-p2).hi
    print('Full vs three bins: rounding ranges overlap for all sums and squared sums.')


def check_contradiction(pop=False,alternate=False):
    sf,qf = sums(KEPT['P'],5,pop)
    if alternate:
        a,b = sums(FULL['P'],5,pop)
        c,d = sums(BINS['P'][2],5,pop)
        sl,ql = a-c,b-d
    else:
        a,b = sums(BINS['P'][0],5,pop)
        c,d = sums(BINS['P'][1],5,pop)
        sl,ql = a+c,b+d
    print('Population SD' if pop else 'Sample SD',
          'full minus >=20' if alternate else 'two low bins',
          '| low S lower',round(sl.lo,5),'Q lower',round(ql.lo,5))
    print(' kept S upper',round(sf.hi,5),'Q upper',round(qf.hi,5))
    # For L = {X<20}, -20 < D <= 48.05, by Y>=0 and full maximum.
    u = 48.05
    for omitted in range(5):
        # n kept but not L = 77 - (71-omitted)
        outside = 6+omitted
        need = max(0,sl.lo-omitted*u-sf.hi)
        q_upper = qf.hi+omitted*u**2-need**2/outside
        print(f' k={omitted}: Q upper {q_upper:.4f} | incompatible: {q_upper<ql.lo}')
        if omitted<=3:
            assert q_upper < ql.lo
    # If only change readings differ, r is the Euclidean norm of the
    # discrepancies inside the retained low-baseline set. For k omissions,
    # the retained low sum can move by at most sqrt(71-k)*r. Its vector norm
    # can drop by at most r. Combine both necessities with Cauchy-Schwarz.
    discrepancies = []
    for k in range(4):
        n = 71-k
        def needed_q(r):
            inside = max(0,sqrt(ql.lo-k*u*u)-r)
            outside = max(0,sl.lo-k*u-sqrt(n)*r-sf.hi)
            return inside**2 + outside**2/(77-n)
        lo,hi = 0,200
        for _ in range(80):
            mid = (lo+hi)/2
            if needed_q(mid)>qf.hi:
                lo=mid
            else:
                hi=mid
        discrepancies.append((lo,lo/sqrt(n)))
    print(' Necessary lower bound for change-only discrepancy norm, RMS:',
          *(round(min(v),5) for v in zip(*discrepancies)))


def attrition():
    for k in FULL:
        # Here and below, "omitted" requires the smaller set to be nested.
        base,paired = sums(BASE[k])[0],sums(FULL[k])[0]
        nw,y,d = FIXED[k]
        if BASE[k][0]>FULL[k][0]:
            print(k,'omitted X sum from baseline to paired end:',base-paired)
            assert (base-paired).hi<35
        gap = paired-nw*(near(y)-near(d))
        print(k,'omitted X sum from paired end to fixed week 48:',gap)
        assert gap.hi<50
    # K101 Table 2.7.3.3-31 (p.60) week 24 vs end.
    print('A count removed at week 24 vs end:',96-76,98-79)


def high_baseline(k):
    s,q = sums(BASE[k])
    t,r = sums(LOW[k])
    n = BASE[k][0]-LOW[k][0]
    assert n==15
    mean = (s-t)/n
    return mean,(q-r)/n-mean.square()


def mid_baseline(k):
    n = BINS[k][2][0]-15
    s,q = sums(BINS[k][2])
    mh,vh = high_baseline(k)
    mean = (s-15*mh)/n
    return mean,(q-15*(vh+mh.square()))/n-mean.square()


def unfiltered_check():
    # Alternate branch WITHOUT the incompatible filtered end results.
    # Requires common baseline coding, as described in nesting.md.
    out={}
    for k in FULL:
        n,x,sx,y,sy,d,sd = BINS[k][2]
        h=15
        xh,vh = high_baseline(k)
        vx,vy,vd = [near(u,.0005).square() for u in (sx,sy,sd)]
        slope=(vy-vx-vd)/(2*vx)
        delta=xh-near(x)
        pred=near(d)+slope*delta
        residual=(n-1)*(vd-vx*slope.square())
        z2=h*(1-h/n)-(h*delta).square()/((n-1)*vx)
        radius=sqrt(residual.hi*z2.hi)/h
        out[k]=pred+Band(-radius,radius)
        print(k,'>=50 X mean',xh,'| linear prediction',pred,'| outer D mean',out[k])
    gap=out['A']-out['P']
    print('Unfiltered-only Cauchy change contrast:',gap)
    assert gap.lo<0<gap.hi


def withdrawn():
    print('WITHDRAWN combined-table exercise. Do not interpret as trial estimates.')
    high_d={}
    high_y={}
    mid_d={}
    for k in FULL:
        n=FULL[k][0]
        m=KEPT[k][0]
        assert n-m==19
        # Earlier conditional calculation. B are four omitted low starters.
        lost = sums(BASE[k])[0]-sums(FULL[k])[0] if k=='P' else 0
        xb = sums(LOW[k])[0]-lost-sums(KEPT[k])[0]
        de = sums(FULL[k],5)[0]-sums(KEPT[k],5)[0]
        maxd=70.05 if k=='A' else 48.05
        for needed in range(1,5):
            # At least one excluded active B must increase by ~70 because
            # the retained maximum is 25 and >=50 starters can gain at most 50.
            ymin = (69.95+(needed-1)*50 if k=='A' else needed*50)
            db = Band(ymin-xb.hi,4*maxd)
            dh = (de-db)/15
            dm = (sums(BINS[k][2],5)[0]-dh*15)/(BINS[k][2][0]-15)
            high_d[k,needed] = dh
            high_y[k,needed] = dh+high_baseline(k)[0]
            mid_d[k,needed] = dm
        print(k,'omitted D total',de)
    for i in range(1,5):
        dh=high_d['A',i]-high_d['P',i]
        dm=mid_d['A',i]-mid_d['P',i]
        dy=high_y['A',i]-high_y['P',i]
        print(f' minimum crossing count {i}: high D upper {dh.hi:.5f},'
              f' high Y upper {dy.hi:.5f}, middle D lower {dm.lo:.5f},'
              f' high-minus-middle D upper {(dh-dm).hi:.5f}')
    # Illustrative homogeneous-effect calibration. With f untreated endpoint
    # mean and 0 <= slope <= 1, expected change g=f-X is nonincreasing with
    # unit Lipschitz constant. Average over independent cross-arm draws.
    expected=[]
    for label,group in [('high',high_baseline),('middle',mid_baseline)]:
        ma,va = group('A')
        mp,vp = group('P')
        diff=ma-mp
        rms=sqrt((va+vp+diff.square()).hi)
        expected.append(Band(-(rms+diff.hi)/2,(rms-diff.lo)/2))
        print(label,'X gap',diff,'| expected D gap before common shift',expected[-1])
    print('Expected high-minus-middle D under the shrinkage model:',expected[0]-expected[1])
    # Illustrative SD scale only. Assumes one within-group variance calibrated
    # to the larger published >=20 groups, no heterogeneity or multiplicity.
    sp2=(29*31.342**2+24*26.536**2)/53
    print('Illustrative common-SD SE of high-minus-middle D:',round(sqrt(sp2*(3/15+1/10)),4))


if __name__ == '__main__':
    check_bins()
    attrition()
    check_contradiction()
    check_contradiction(alternate=True)
    check_contradiction(pop=True)
    unfiltered_check()
    withdrawn()
