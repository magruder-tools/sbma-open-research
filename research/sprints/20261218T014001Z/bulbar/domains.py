#!/usr/bin/env python3
"""W11 | Associations between levels and between changes.
Python 3.10+, standard library. Source locators and derivations in domains.md.
Each list contains five components then their sum. All calculations are
conditional on common, equally weighted participants and linear additivity.
"""
from itertools import combinations
from math import sqrt
from statistics import mean

# Hashizume 2015 Table 5.
BASE15=[3.1,1.7,2.5,1.4,.4,6.9]
END15=[2.9,1.6,2.6,1.2,.5,6.2]
M15=[.22,.27,.66,.10,.02,1.27]
R15=[.14,.29,.49,.11,.05,.48]
SE15=[.25,.15,.22,.15,.09,.44]
# Inagaki 2022 Table 2.
BASE22=[7.2,7.,18.6,1.89,14.,3.27]
END22=[3.4,7.4,19.6,1.91,13.8,3.39]
M22=[.57,.61,.37,.51,.51,.487]
R22=[.1683,.2761,.0308,.4956,.1196,.4532]
SE22=[.48,.32,1.70,.15,.61,.154]


def band(xs,h):
    return [(a-b,a+b) for a,b in zip(xs,h)]


def ratio(values,divisors):
    return [(a/h,b/g) for (a,b),(g,h) in zip(values,divisors)]


def sqsum(v):
    return sum(x*x for x in v)


def pairs(v):
    return [2*a*b for a,b in combinations(v,2)]


def stats(v,n):
    s=v[:-1]
    cross=v[-1]**2-sqsum(s)
    weights=pairs(s)
    r=cross/sum(weights)
    noise=sqrt(sqsum(weights)/(n-1))/sum(weights)
    return cross,r,noise


def bands(v):
    # Outer intervals. Input standard deviations are all nonnegative.
    low,hi=zip(*v)
    a=low[-1]**2-sqsum(hi[:-1])
    b=hi[-1]**2-sqsum(low[:-1])
    c=sum(pairs(low[:-1]))
    d=sum(pairs(hi[:-1]))
    return (a,b),(a/(c if a<0 else d),b/(d if b<0 else c))


def show(label,row):
    a,r=bands(row)
    print(f'  {label:30} net {a[0]:.6f} to {a[1]:.6f} | weighted r {r[0]:.6f} to {r[1]:.6f}')


def centers(v):
    return [mean(pair) for pair in v]


def sd15_integer():
    # Aggregate moment limits conditional on W10 at n=41.
    def sd(u,q):
        return sqrt((q-u*u/41)/40)
    ranges=[(9,95,95),(11,37,37),(27,89,89),(4,32,34),(1,11,11),(52,340,350)]
    return [(sd(u,q),sd(u,v)) for u,q,v in ranges]


def triangle(x,d,lam):
    # Baseline common correlation matrix expressed as unit vectors u_i.
    # Norm(sum d_i u_i) >= lam * baseline SD - sum |d_i - lam*x_i|.
    error=sum(max(abs(q-lam*a),abs(p-lam*b)) for (a,b),(p,q) in zip(x[:-1],d[:-1]))
    bound=max(0,lam*x[-1][0]-error)
    ratio=(bound/d[-1][1])**2
    print(f'  triangle lambda {lam:g} | SD floor {bound:.6f} vs {d[-1][1]:.6f} | variance ratio floor {ratio:.6f}')


def common_weight(x,d,c):
    # Every baseline pair correlation is between -c and 1. At fixed change
    # SD weights, find a valid lower bound on baseline net covariance.
    wx=list(zip(pairs([v[0] for v in x[:-1]]),pairs([v[1] for v in x[:-1]])))
    wd=list(zip(pairs([v[0] for v in d[:-1]]),pairs([v[1] for v in d[:-1]])))
    ar=bands(x)[0][0]
    dr=bands(d)[0][1]
    def bound(lam):
        return lam*ar+sum(min(0,p-lam*b,-c*(q-lam*a))
                          for (a,b),(p,q) in zip(wx,wd))
    values=[(p+c*q)/(b+c*a) for (a,b),(p,q) in zip(wx,wd)]
    best=max(map(bound,[0,*values]))
    diff=best-dr
    denom=sum(b if diff>=0 else a for a,b in wd)
    print(f'  baseline pair floor {-c:.1f} | same-weight mean correlation decline >= {diff/denom:.6f}')


def linear_factor(x,y,d):
    # If baseline and change have only a single shared linear factor,
    # some common multiple of baseline must remove its loading on the sum.
    # A positive minimum adjusted net covariance excludes that exact fit.
    (a0,a1),(b0,b1),(d0,d1)=[bands(u)[0] for u in (x,y,d)]
    h0=(b0-a1-d1)/2
    h1=(b1-a0-d0)/2
    lower=d0-max(h0*h0,h1*h1)/a0
    print(f'  net cross-domain covariance floor over all linear adjustments {lower:.6f}')


def main15():
    print('2015 SBMAFRS')
    x=band(BASE15,[.05]*6)
    y=band(END15,[.05]*6)
    m=band(M15,[.005]*6)
    r=band(R15,[.005]*6)
    se=band(SE15,[.005]*6)
    d=sd15_integer()
    for label,z in [('baseline',x),('change via SRM',ratio(m,r)),('change via common SE divisor',se),('change via W10 integers',d)]:
        show(label,z)
    for label,z in [('baseline',BASE15),('change, midpoint SDs',centers(d))]:
        a,p,s=stats(z,41)
        print(f'  {label} r {p:.6f} | random pairing SD {s:.6f} | ratio {p/s:.6f}')
    for label,z in [('baseline',x),('change',d)]:
        # SD of sum of other domains by reverse and forward triangle inequalities.
        sub=z[:-2]+[(z[-1][0]-z[-2][1],z[-1][1]+z[-2][1])]
        show(label+' without breathing',sub)
    triangle(x,d,.645)
    triangle(x,se,.107)
    for c in [0,.3,1]:
        common_weight(x,d,c)
    linear_factor(x,y,d)
    # If the same absolute, independent error variance applies at both visits,
    # Var(change)>=2 Var(error), under independence of true changes and error.
    print('  Approximate reliability floors if visit error variances are constant',
          [round(1-.5*(v/u)**2,3) for v,u in zip(centers(d),BASE15)])
    print('  Published short-interval retest ICCs in different group',[.890,.828,.935,.957,.076,.910])
    # Counterexample for variance summaries only. Chosen within print intervals,
    # equicorrelated baseline and mutually independent regression residuals.
    ux=[3.07688899,1.68343612,2.48021101,1.38573332,.39364415]
    uy=[2.93171331,1.62405840,2.62887185,1.22209468,.52406384]
    ud=[p for p,q in d[:-1]]
    rho=.45425384
    b=[(v*v-u*u-z*z)/(2*u*u) for u,v,z in zip(ux,uy,ud)]
    residual=[z*z-(p*u)**2 for z,p,u in zip(ud,b,ux)]
    assert min(residual)>0
    defined=[]
    for s,load,ref in [(ux,[1.]*5,x),(uy,[1+p for p in b],y),(ud,b,d)]:
        g=[p*v for p,v in zip(load,ux)]
        total=sqrt(sqsum(s)+rho*sum(pairs(g)))
        assert all(a<=v<=h for v,(a,h) in zip(s+[total],ref))
        defined.append(round(total,7))
    print('  Independent regression residual model SDs, baseline / follow-up / change',defined)
    print('  Slopes',[round(p,5) for p in b])
    print('  Residual variances',[round(p,5) for p in residual])
    print('  W10 integer trunk SRM and upper total SRM',(27/41)/d[2][0],(52/41)/d[5][0])


def main22(fvc,vary):
    print('2022 SBMAFC | FVC divisor',fvc,'round all scaling divisors',vary)
    w=[7.84,6.4,22.4,2.,fvc,1.]
    scale=band(w,[.005,.05,.05,.05,.05,0] if vary else [0]*6)
    x=ratio(band(BASE22,[.05,.05,.05,.005,.05,.005]),scale)
    y=ratio(band(END22,[.05,.05,.05,.005,.05,.005]),scale)
    m=band(M22,[.005]*5+[.0005])
    r=band(R22,[.00005]*6)
    d=ratio(ratio(m,r),scale)
    se=ratio(band(SE22,[.005]*5+[.0005]),scale)
    for label,z in [('baseline',x),('change via SRM',d),('change via common SE divisor',se)]:
        show(label,z)
    for label,z in [('baseline',[a/h for a,h in zip(BASE22,w)]),
                    ('change',[a/b/h for a,b,h in zip(M22,R22,w)])]:
        a,p,s=stats(z,54)
        print(f'  {label} r {p:.6f} | random pairing SD if n=54 {s:.6f} | ratio {p/s:.6f}')
    # Any nonnegative tongue SD can only reduce the positive upper bound.
    print(f'  Unrestricted tongue change SD | upper r {bands([(0.,0.)]+d[1:])[1][1]:.6f}')
    triangle(x,d,.5445)
    for c in [0,.3,1]:
        common_weight(x,d,c)
    # Follow-up tongue SD is inconsistent. Permit its full range under pairing.
    y[0]=(x[0][0]-d[0][1],x[0][1]+d[0][1])
    linear_factor(x,y,d)
    print(f'  Add 0.5 of walking | lower SRM at printed centers '
          f'{(.487+.5*.51/2)/(.487/.4532+.5*.51/2/.4956):.6f}')
    changes=ratio(m,scale)
    print('  Mean change sum at centers and interval',
          round(sum(a/b for a,b in zip(M22[:-1],w)),6),
          [round(sum(v),6) for v in zip(*changes[:-1])])


if __name__=='__main__':
    main15()
    for f in (11.8,11.1):
        for vary in (False,True):
            main22(f,vary)
