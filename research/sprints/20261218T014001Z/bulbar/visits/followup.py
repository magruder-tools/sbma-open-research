"""W15e. Sensitivity of a second-year mean ratio to matching and rounding.
All calculations use sets of aggregate moments. No patient reconstruction.
"""
from separate import *
def part(n,lo,hi,u,needed):
    # Aggregate moment possibilities when a sample must contain the indicated endpoints.
    if n<len(needed):return set()
    return {(s+sum(needed),q+sum(v*v for v in needed))
            for s,q in reach(n-len(needed),lo*u,hi*u)}
def kept(n,k,lo,hi,u,needed,total,ss):
    # Set of retained sums compatible with the full sum, squared sum and endpoints.
    for w in product([0,1],repeat=len(needed)):
        i=[d for d,f in zip(needed,w) if f]
        j=[d for d,f in zip(needed,w) if not f]
        c=part(k,lo,hi,u,i)
        for x,y in part(n-k,lo,hi,u,j):
            if (total-x,ss-y) in c:yield (total-x)/u
def nest_sum(a,b,u,rule):
    # All month-12 placebo assessments assumed in month-24 total.
    # 4 of 5 in original and 17 of 18 in remainder common to both visits.
    assert (a.n,b.n)==(23,5)
    if a.lo>b.lo or a.hi<b.hi:return
    required=[]
    if a.lo<b.lo:required.append(a.lo*u)
    if a.hi>b.hi:required.append(a.hi*u)
    for x,s in fit(a,u,rule):
        for y,t in fit(b,u,rule):
            initial=set(kept(5,4,b.lo,b.hi,u,[b.lo*u,b.hi*u],y,t))
            added=set(kept(18,17,a.lo,a.hi,u,required,x-y,s-t))
            for j,k in product(initial,added):yield j+k
def year(D,u,rule):
    x=totals([{i[0] for i in nested(D['all',12,z,'placebo'],D['initial',12,z,'placebo'],u,rule)} for z in names])
    y=totals([set(nest_sum(D['all',24,z,'placebo'],D['initial',24,z,'placebo'],u,rule)) for z in names])
    assert x and y
    rates=[100*(1-j/i) for i,j in product(x,y)]
    ratios=[100*(1-halfup(j/126,100)/halfup(i/126,100)) for i,j in product(x,y)]
    return dict(step=1/u,rounding=rule,initial_sum_min=min(x),initial_sum_max=max(x),
              end_sum_min=min(y),end_sum_max=max(y),decline_min=min(rates),decline_max=max(rates),
              nearest=min(rates,key=lambda v:abs(6.1-v)),can_direct=any(abs(v-6.1)<=.050000001 for v in rates),
              can_double=any(halfup(halfup(v,100),10)==6.1 for v in rates),
              can_round_means=any(abs(v-6.1)<=.050000001 for v in ratios),
              nearest_from_rounded=min(ratios,key=lambda v:abs(6.1-v)))
def direct(D):
    # Use only means and denominators. Permit .055 on either side of the printed mean.
    for v in [12,24]:
        for key,zs in [('repeat',names[::2]),('pool',names[1::2]),('all6',names)]+[(z,[z]) for z in names]:
            r=0.;s=0.
            g={}
            for a in arms:
                for b in ['all','initial']:
                    c=[D[b,v,z,a] for z in zs]
                    g[a,b]=sum(x.m for x in c)/len(c)
                    if b=='all':A=c[0].n
                    if b=='initial':B=c[0].n
                g[a,'other']=(A*g[a,'all']-B*g[a,'initial'])/(A-B)
                r+=A/(A-B);s+=(A+B)/(A-B)
            sub,ot=[g['active',j]-g['placebo',j] for j in ['initial','other']]
            yield dict(month=v,domain=key,initial=sub,initial_lo=sub-.11,initial_hi=sub+.11,
                 other=ot,other_lo=ot-.055*s,other_hi=ot+.055*s,
                 separation=sub-ot,lo=sub-ot-.11*r,hi=sub-ot+.11*r)
def sd_cap(n,lo,hi,mean):
    # For fixed sum, maximum squared sum puts all but at most one at endpoints.
    a,b=[n*(mean+h-lo)/(hi-lo) for h in [-.05,.05]]
    z=[a,b]+[j for j in range(n+1) if a<=j<=b]
    return (hi-lo)*sqrt(max(floor(h)+(h-floor(h))**2-h*h/n for h in z)/(n-1))
if __name__=='__main__':
    D=film()
    assert .547<sd_cap(5,3,4,3.4)<.548 and .447<sd_cap(5,2,3,2.8)<.448
    save('nest_year',[year(D,u,rule) for u,rule in [(1,'two_then_one'),(2,'two_then_one'),(1,.055),(2,.055),(1,.1)]])
    save('mean_only',direct(D))
