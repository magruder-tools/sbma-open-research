#!/usr/bin/env python3
"""W12 | Which degree of perceived change separates the scores?
Python 3.10+, standard library only. All inputs are public aggregate data.
Figure 1A and 1B of Zanovello et al., DOI 10.1007/s00415-026-14032-4.
These are separate histograms, with no linkage across panels or people.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import ceil, floor, sqrt

# In each panel, the three histograms are unchanged, slightly worse, much worse.
# Keys are score changes. Counts are visit intervals. Omitted bins are empty.
FULL = [
    {4:1,1:5,0:10,-1:8,-2:7,-3:2,-4:1},
    {3:1,2:1,0:5,-1:12,-2:4,-3:2,-4:1,-5:3,-6:1,-10:1},
    {2:1,1:1,0:2,-1:3,-2:1,-3:4,-5:2,-8:1},
]
MOD = [
    {1:5,0:14,-1:10,-2:5},
    {1:1,0:16,-1:6,-2:3,-3:2,-4:2,-5:1},
    {1:1,0:2,-1:6,-2:2,-3:3,-5:1},
]
# Table 2 mean differences vs unchanged, multiplied by 100.
# Full, modified, bulbar, upper, trunk, lower, respiratory.
PRINTED = [(-113,-146),(-53,-109),(-55,-50),(-14,15),(-34,-79),(-19,-31),(12,2)]
NS = (34,31,15)


def pooled(groups):
    return sum((Counter(g) for g in groups),Counter())


def n(g):
    return sum(g.values())


def total(g):
    return sum(k*v for k,v in g.items())


def mean(g):
    return total(g)/n(g)


def sd(g):
    return sqrt((sum(k*k*v for k,v in g.items())-total(g)**2/n(g))/(n(g)-1))


def count(g,x):
    return sum(v for k,v in g.items() if k<=x)


def median(g):
    return sum(min(k for k in g if count(g,k)>=i) for i in [(n(g)+1)//2,(n(g)+2)//2])/2


def auc(worse,reference):
    # Count all cross-group interval pairs, half credit for ties.
    numerator=sum(v*(n(reference)-count(reference,x)+.5*reference.get(x,0))
                  for x,v in worse.items())
    return numerator/n(worse)/n(reference)


def partition(groups):
    a=pooled(groups)
    N=n(a)
    ranks={x:count(a,x)-(v-1)/2 for x,v in a.items()}
    correction=1-sum(v**3-v for v in a.values())/(N**3-N)
    mu=[sum(ranks[k]*v for k,v in g.items() if v)/n(g) for g in groups]
    scale=12/(N*(N+1)*correction)
    h=scale*sum(n(g)*(m-(N+1)/2)**2 for m,g in zip(mu,groups))
    u,s,w=map(n,groups)
    h1=scale*u*s/(u+s)*(mu[0]-mu[1])**2
    h2=scale*(u+s)*w/N*((u*mu[0]+s*mu[1])/(u+s)-mu[2])**2
    assert abs(h-h1-h2)<1e-10
    return h,h1,h2,h2/h


def envelope(reference,g,budget):
    # Every monotone randomized rule is a mixture of score thresholds.
    # At fixed unchanged-group rate, a best mixture has at most two cutoffs.
    rates={(F(0),F(0))}
    for t in sorted(set(reference)|set(g)):
        rates.add((F(count(reference,t),n(reference)),F(count(g,t),n(g))))
    best=max(y+(v-y)*(budget-x)/(u-x) for x,y in rates for u,v in rates
             if x<=budget<=u and u>x)
    return float(best)


def changes(groups,labels=False):
    yield groups
    for idx,g in enumerate(groups):
        for x in g:
            options=([(j,x) for j in range(3) if j!=idx] if labels
                     else [(idx,x-1),(idx,x+1)])
            for j,y in options:
                result=[Counter(d) for d in groups]
                result[idx][x]-=1
                result[j][y]+=1
                yield result


def sensitivity(groups,labels):
    values=[]
    for g in changes(groups,labels):
        values.append((partition(g)[-1],auc(g[1],g[0]),auc(g[2],g[0]),
                       count(g[1],-1),count(g[0],-1)))
    for title,vec in zip(['H share much','AUC slight','AUC much','slight flags','unchanged flags'],zip(*values)):
        print(f'  {title:16} {min(vec):.5f} to {max(vec):.5f}')


def check_scales():
    # At fixed U change sum u, recover possible integer sums in each other
    # category. A whole-point shift of all changes in all three groups leaves
    # all contrasts invariant. Only u modulo 34 matters for this check.
    def possible(u,reported,size):
        c=F(reported,100)+F(u,34)
        return range(ceil((c-F(1,200))*size),floor((c+F(1,200))*size)+1)

    def options(sw,mw):
        return [(u,s,w) for u in range(34) for s in possible(u,sw,31)
                for w in possible(u,mw,15)]

    def residual(target,*parts):
        d=tuple(a-sum(o) for a,*o in zip(target,*parts))
        return min((tuple(d[i]-NS[i]*k for i in range(3)) for k in range(-8,9)),
                   key=lambda z:sum(map(abs,z)))

    rows=[options(*x) for x in PRINTED]
    # Incorporate the observed histogram sums modulo integer shifts.
    for i,groups in enumerate([FULL,MOD]):
        sums=tuple(map(total,groups))
        rows[i]=[v for v in rows[i] if residual(sums,v)==(0,0,0)]
    print('Table 2 separate integer-sum options modulo a common change offset',list(map(len,rows)))
    out=[residual(g,b,u,t,l,r) for g,m,b,u,t,l,r in product(*rows) if residual(m,t,l)==(0,0,0)]
    assert out
    size=min(sum(map(abs,v)) for v in out)
    print('Minimum aggregate point discrepancy, requiring modified sum consistency',size)
    print('Minimum by anchor group',sorted(set(v for v in out if sum(map(abs,v))==size)))
    assert size==1


def robustness():
    # Use the unlinked counts without presuming a cross-panel pairing.
    # For a score perturbation both panels keep the same denominators.
    # For a relabeling only compare panels with matching new denominators.
    for labels in (False,True):
        margin=[]
        for f in changes(FULL,labels):
            for m in changes(MOD,labels):
                if tuple(map(n,f))!=tuple(map(n,m)):
                    continue
                slight=max(0,count(f[1],-1)-count(m[1],-1))/n(f[1])
                much=min(count(f[2],-1),n(m[2])-count(m[2],-1))/n(f[2])
                margin.append(slight-much)
        print('Worst possible lower minus upper fraction,',
              'one label' if labels else 'one 1-point shift per scale',
              f'{min(margin):.6f}')
    for k in (1,2):
        # Piecewise linear envelope. All breakpoints are on this grid.
        differences=[envelope(FULL[0],FULL[k],F(i,34))-envelope(MOD[0],MOD[k],F(i,34))
                     for i in range(35)]
        print('Anchor',k,'unchanged counts with better modified envelope',
              [i for i,d in enumerate(differences) if d< -1e-9])
    for name,g in [('Full',FULL),('Modified',MOD)]:
        obs=[envelope(x[0],x[1],F(18,34)) for x in changes(g,False)]
        print(name,'one score shift, envelope at 18/34',f'{min(obs):.6f} to {max(obs):.6f}')
        # Clipping all declines at two points erases more extreme categories.
        clipped=[]
        for a in g:
            z=Counter()
            for x,v in a.items():
                z[max(-2,x)]+=v
            clipped.append(z)
        print(name,'limited to 2-point losses, envelope at 18/34',
              f'{envelope(clipped[0],clipped[1],F(18,34)):.6f}')


def main():
    for idx,(name,groups) in enumerate([('Full',FULL),('Modified',MOD)]):
        u,s,w=groups
        print(name)
        assert tuple(map(n,groups))==NS
        assert [round(100*(mean(g)-mean(u))) for g in groups[1:]]==list(PRINTED[idx])
        assert [median(g)-median(u) for g in groups[1:]]==[0,-1]
        h,h1,h2,r=partition(groups)
        assert round(h,2)==[5.72,6.60][idx]
        print('  grouped sums',list(map(total,groups)),'medians',list(map(median,groups)))
        print(f'  pooled change SD {sd(pooled(groups)):.6f} | H {h:.6f} | H1 {h1:.6f} | H2 {h2:.6f} | H2 / H {r:.6f}')
        print(f'  AUC slight vs stable {auc(s,u):.6f} | much vs stable {auc(w,u):.6f} | much vs slight {auc(w,s):.6f}')
        print(f'  AUC all worse vs stable {auc(pooled([s,w]),u):.6f}')
        print('  flags at scores <= -1 through <= -5',[[count(g,-k) for g in groups] for k in range(1,6)])
        for g in (s,w):
            print(f'  vs stable mean {mean(g)-mean(u):.6f}, monotone detection upper at 18/34 stable flags {envelope(u,g,F(18,34)):.6f}')
        print(' One interval score shifted by at most 1')
        sensitivity(groups,False)
        print(' One interval reassigned to another anchor')
        sensitivity(groups,True)
    for k in (1,2):
        f=mean(FULL[k])-mean(FULL[0])
        m=mean(MOD[k])-mean(MOD[0])
        print(f'Mean shift vs stable group {k} | total {f:.6f} | modified {m:.6f} | remainder {f-m:.6f} | remainder share {(f-m)/f:.6f}')
    d1,d2=[auc(FULL[k],FULL[0])-auc(MOD[k],MOD[0]) for k in (1,2)]
    print(f'AUC difference zero at fraction much {d1/(d1-d2):.6f}')
    u,s,w=MOD
    clipped=sum(max(x,-2)*v for x,v in s.items())/n(s)-mean(u)
    print(f'Modified slight contrast clipped at -2 {clipped:.6f}, excess past -2 accounts for {1-clipped/(mean(s)-mean(u)):.6f}')
    print('Full loss without modified loss bounds by anchor')
    for f,m in zip(FULL,MOD):
        print(max(0,count(f,-1)-count(m,-1)),min(count(f,-1),n(m)-count(m,-1)))
    check_scales()
    robustness()


if __name__=='__main__':
    main()
