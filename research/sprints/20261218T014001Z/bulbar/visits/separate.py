"""W15d-e. Aggregate intervals. No attempt at reconstructing a disease history."""
from appendix import *
from itertools import product
def codes(D,arm,v,z,unit,rule):
    a,b=D['all',v,z,arm],D['initial',v,z,arm]
    for al,init,rest in nested(a,b,unit,rule):
        yield al/a.n,init/b.n,rest/(a.n-b.n)
def available(D,unit,rule):
    for visit in [12,24]:
        for key,zs in [('repeat',names[::2]),('pool',names[1::2]),('all6',names)]+[(n,[n]) for n in names]:
            for m,g in enumerate(['all','initial','others']):
                x={}
                for a in arms:
                    v=[[r[m]for r in codes(D,a,visit,z,unit,rule)]for z in zs]
                    x[a]=[sum(op(t) for t in v)/len(v) for op in [min,max]]
                yield dict(step=1/unit,rounding=rule,month=visit,domain=key,observed=g,
                   placebo_lo=x['placebo'][0],placebo_hi=x['placebo'][1],active_lo=x['active'][0],active_hi=x['active'][1],
                   contrast_lo=x['active'][0]-x['placebo'][1],contrast_hi=x['active'][1]-x['placebo'][0])
def retained(c,num,unit,rule):
    # Bounds on aggregate sum in a subset of num records. Require the full observed range.
    a,b=c.lo*unit,c.hi*unit
    assert num<=c.n
    for s,q in fit(c,unit,rule):
        for lower in [0,1]:
            for upper in [0,1]:
                # Allocate at least one observation at each endpoint.
                i=[x for x,f in [(a,lower),(b,upper)] if f]
                j=[x for x,f in [(a,lower),(b,upper)] if not f]
                take=num-len(i)
                drop=c.n-num-len(j)
                if min(take,drop)<0:continue
                for r,w in reach(drop,a,b):
                    keep=s-r-sum(j)
                    if (keep-sum(i),q-w-a*a-b*b) in reach(take,a,b):
                        yield keep/unit
def totals(v):
    # Minkowski sum of sets of possible totals for each measure.
    out={0.}
    for s in v:
        out={a+b for a in out for b in s}
    return out
def paired(D,unit,rule):
    # Official change means from the paper at 24 and registry at 12 months.
    observed={12:(-.25,.06),24:(-.53,-.14)}
    for ai,arm in enumerate(arms):
        for v in [12,24]:
            n=D['initial',v,names[0],arm].n
            mean=observed[v][ai]
            shifts=[]
            for z in names:
                b=D['initial',0,z,arm];a=D['initial',v,z,arm]
                sib=D['all',v,z,arm]
                t={i[1] for i in nested(sib,a,unit,rule)}
                s=set(retained(b,n,unit,rule))
                assert len(s) and len(t)
                shifts.append({x-y for x in t for y in s})
            pairs=[(x/(3*n),y/(3*n)) for x,y in product(totals(shifts[::2]),totals(shifts[1::2]))
                   if abs((x+y)/(6*n)-mean)<=.0050001]
            assert pairs
            for label,F in [('repeat',lambda x,y:x),('pool',lambda x,y:y),('repeat_minus_pool',lambda x,y:x-y)]:
                q=[F(x,y) for x,y in pairs]
                yield dict(step=1/unit,rounding=rule,month=v,arm=arm,n=n,domain=label,lo=min(q),hi=max(q))
def possible_61(D,unit,rule):
    for n in [21,20,19]:
        sums=[]
        for v in [12,24]:
            vals=[set(retained(D['all',v,z,'placebo'],n,unit,rule)) for z in names]
            sums.append(totals(vals))
        out=[100*(1-b/a) for a in sums[0] for b in sums[1]]
        yield dict(step=1/unit,rounding=rule,overlap=n,decline_min=min(out),decline_max=max(out),
                  possible_reported=any(6.05-1e-9<=x<=6.15+1e-9 for x in out))
if __name__=='__main__':
    D=film()
    tests=[(1,'two_then_one'),(2,'two_then_one'),(1,.055),(2,.055),(1,.10)]
    for name,F in [('visits',available),('paired',paired),('year',possible_61)]:
        save(name,[x for u,t in tests for x in F(D,u,t)])
