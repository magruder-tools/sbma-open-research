#!/usr/bin/env python3
"""W10 | Check the denominators in two SBMA change tables.
Python 3.10+, standard library only. Data are aggregate. See denominators.md.
"""
from fractions import Fraction as F
from math import atan, ceil, cos, floor, isqrt, pi, sin, sqrt
from statistics import NormalDist

# Absolute mean change, printed standard error, absolute SRM, scale span.
# Hashizume et al. 2015 Table 5. Inagaki et al. 2022 Table 2.
SCORES={
    41:[('bulbar',.22,.25,.14,20),('upper',.27,.15,.29,8),
        ('trunk',.66,.22,.49,16),('lower',.10,.15,.11,8),
        ('breathing',.02,.09,.05,4),('SBMAFRS',1.27,.44,.48,56),
        ('ALSFRS-R',.73,.31,.39,48),('limb Norris',.56,.38,.25,63),
        ('bulbar Norris',.73,.42,.29,39)],
    54:[('SBMAFRS',1.24,.49,.3593,56),('ALSFRS-R',.74,.33,.3176,48)]
}
# Other rows of Inagaki 2022 Table 2. m, SE, SRM, mean and SE display precision.
OTHER=[(.57,.48,.1683,2),(.61,.32,.2761,2),(.37,1.70,.0308,2),
       (.51,.15,.4956,2),(.51,.61,.1196,2),(.487,.154,.4532,3)]
# Absolute changes all correspond to negative changes in the tables.
VISITS={
    41:[(14.5,14.4),(6,5.7),(12,11.3),(5,4.9),(3.8,3.7),
        (41.3,40.0),(41.8,41.0),(55.7,55.1),(33.3,32.6)],
    54:[(43.2,42.0),(41.6,40.9)]
}


def band(x,digits):
    f=F(str(x))
    h=F(1,2*10**digits)
    return f-h,f+h


def integers(left,right):
    return range(ceil(left),floor(right)+1)


def mean_sums(x,n,step=F(1),digits=2):
    lo,hi=band(x,digits)
    return integers(n*lo/step,n*hi/step)


def fits(row,group,n,step=F(1),ddof=1,mode='ignoreSE'):
    """Check integer units u=sum(change), v=sum(change^2), in step units.
    v and u have equal parity. Compare squared inequalities exactly.
    ddof=1: sample SD, ddof=0: population SD. The rounding bands include ties.
    """
    label,mean,err,r,span=row
    el,eh=band(err,2)
    rl,rh=band(r,2 if group==41 else 4)
    div2=round(sqrt(n))**2
    # mode A retains the SRM formula and alters SE. B retains ordinary SE
    # and calculates SRM using the printed-error formula before rounding.
    semdiv2=mode if isinstance(mode,int) else (div2 if mode=='A' else n)
    r_factor=F(n,div2) if mode=='B' else F(1)
    result=[]
    for u in mean_sums(mean,n,step):
        center=F(u*u,n)
        t=F(u*u*(n-ddof),n*n)*r_factor
        qlo=center+t/(rh*rh)
        qhi=center+t/(rl*rl)
        if mode!='ignoreSE':
            qlo=max(qlo,center+(n-ddof)*semdiv2*el**2/step**2)
            qhi=min(qhi,center+(n-ddof)*semdiv2*eh**2/step**2)
        qhi=min(qhi,n*(span/step)**2)
        for v in integers(qlo,qhi):
            if (u-v)%2==0 and v>=abs(u):
                result.append((u,v))
    return result


def common(group,step=F(1),ddof=1,mode='ignoreSE'):
    sets=[]
    for row in SCORES[group]:
        allowed=set()
        for n in range(2,group+1):
            ok=bool(mean_sums(row[1],n,step)) if mode=='means' else bool(fits(row,group,n,step,ddof,mode))
            if ok:
                allowed.add(n)
        sets.append(allowed)
    return sorted(set.intersection(*sets)),sets


def bounded_moment_check(n,u,v,span):
    """Existence only on a restricted support. No records or backtracking.
    A bit is set for each possible square total at a given count and sum.
    A positive check demonstrates feasibility of the two change moments
    alone. It imposes no conditions on the two separate visits.
    """
    cap=min(span,10,isqrt(v))
    limit=(1<<(v+1))-1
    states={0:1}
    for i in range(n):
        nxt={}
        for total,bits in states.items():
            for j in range(-cap,cap+1):
                if abs(u-total-j)>(n-i-1)*cap:
                    continue
                nxt[total+j]=nxt.get(total+j,0) | ((bits << (j*j)) & limit)
        states=nxt
    return bool((states.get(u,0)>>v)&1)


def continuous(group):
    rows=[(m,e,r,2) for _,m,e,r,_ in SCORES[group]]
    if group==54:
        rows+=OTHER
    lower,upper=0,float('inf')
    for m,e,r,digits in rows:
        ml,mh=band(m,digits)
        el,eh=band(e,digits)
        rl,rh=band(r,2 if group==41 else 4)
        lower=max(lower,(ml/(eh*rh))**2)
        upper=min(upper,(mh/(el*rl))**2)
    print('All',len(rows),'continuous summaries: squared divisor',
          f'[{float(lower):.5f}, {float(upper):.5f}], integers',list(integers(lower,upper)))


def main():
    for group,rows in SCORES.items():
        print('Published group size',group)
        continuous(group)
        for task in ['means','ignoreSE','usual','A','B']:
            matched,sets=common(group,mode=task)
            print(task,'common n',matched,'| rows passing at group n',sum(group in s for s in sets),'of',len(rows))
            if group==54 and task=='ignoreSE':
                print('Individual measures',[(row[0],sorted(s)) for row,s in zip(rows,sets)])
        for step,dof in [(F(1,2),1),(F(1,4),1),(F(1),0)]:
            print('Ignoring SE | step',step,'SD degrees removed',dof,
                  'common n',common(group,step=step,ddof=dof)[0])
        assert common(group)[0]==[group]
        print('At stated n | common integer squared divisors for integer scales',
              [d for d in range(1,2*group+1) if all(fits(row,group,group,mode=d) for row in rows)])
        print('Scenario A: active divisor',round(sqrt(group)))
        for row,(pre,post) in zip(rows,VISITS[group]):
            allowed=fits(row,group,group,mode='A')
            assert allowed
            pairs=[(u,v) for u,v in allowed if bounded_moment_check(group,u,v,row[-1])]
            assert pairs
            possible_changes={i-j for i in mean_sums(pre,group,digits=1) for j in mean_sums(post,group,digits=1)}
            visit_ok=any(u in possible_changes for u,v in allowed)
            print(' ',row[0],'| change sums',sorted(set(u for u,v in allowed)),
                  '| square totals',[v for u,v in allowed],
                  '| bounded change moments feasible',bool(pairs),
                  '| visit means compatible',visit_ok)
            if group==54:
                assert len(pairs)==1
                u,v=pairs[0]
                sd=sqrt((v-u*u/group)/(group-1))
                print(f'  SD {sd:.6f} | SRM {u/group/sd:.6f} | SE by sqrt(n) {sd/sqrt(group):.6f}'
                      f' | SE by 7 {sd/7:.6f}')
    planning()


def planning():
    # Hypothetical 50% reduction in annual decline, two independent equal arms,
    # two-sided normal approximation, 80% power, 5% type I error.
    z=NormalDist()
    const=2*(z.inv_cdf(.975)+z.inv_cdf(.8))**2
    # Visual coordinates from the two published Figure 3 images. y grows down.
    values=[(41,555,14,[('SBMAFRS',.48,410.5),('ALSFRS-R',.39,334.5),('NBS',.29,151.5)]),
            (54,427,10,[('SBMAFC',.4532,298.5),('SBMAFRS',.3593,226.5),('ALSFRS-R',.3176,167.5)])]
    for n,y0,y1000,curves in values:
        print('Figure 3 n',n,'| planned per arm at 50% effect')
        for name,r,y in curves:
            a=const/(.5*r)**2
            b=a*n/round(sqrt(n))**2
            obs=1000*(y0-y)/(y0-y1000)
            print(f' {name} | by SRM {a:.1f} | adjusted SRM {b:.1f} | visual {obs:.1f}')
    q=.487/.4532
    print(f'Composite approximate SE with ordinary n=54 {q/sqrt(54):.5f} | using 7 {q/7:.5f}')
    print(f'Tongue pressure SD lower by visits {7.15-3.45:.3f} | upper by SRM {.575/.16825:.3f}')


def adjacent_check():
    # Kishimoto et al. 2022 Tables 3 and 4. Paired t P and absolute SRM.
    # No SE column. This only checks whether multiplying SRM by a divisor
    # would recover the statistic in an adjacent analysis.
    data={
        30:[(.115,.30),(.687,.07),(.029,.42),(.855,.03),(.988,.00),
            (.054,.37),(.900,.02),(.455,.14),(.054,.37),(.294,.20),
            (.138,.28),(.004,.57),(.018,.46),(.008,.52)],
        16:[(.188,.34),(.423,.21),(.178,.35),(.289,.27),(.871,.04),
            (.024,.63),(.002,.94),(.007,.78),(.413,.21),(.306,.26),
            (.023,.63),(.395,.22),(.172,.36),(.596,.14)]
    }

    def integral(theta,k):
        # Integral from 0 to theta of cos(x)^k dx
        if k==0:
            return theta
        if k==1:
            return sin(theta)
        return (sin(theta)*cos(theta)**(k-1)+(k-1)*integral(theta,k-2))/k

    def t_p(t,df):
        # Two-sided Student t tail by the substitution t=sqrt(df)*tan(x)
        return 1-integral(atan(t/sqrt(df)),df-1)/integral(pi/2,df-1)

    for n,pairs in data.items():
        for formula,divisor in [('sqrt(n)',sqrt(n)),('nearest',round(sqrt(n))),('sqrt(n-5)',sqrt(n-5))]:
            hit=0
            for p,r in pairs:
                lo=t_p(divisor*(r+.005),n-1)
                hi=t_p(divisor*max(0,r-.005),n-1)
                hit+=lo<=p+.0005 and hi>=p-.0005
            print('Ataxia paper n',n,formula,'paired P bands consistent',hit,'of',len(pairs))


if __name__ == '__main__':
    main()
    adjacent_check()
