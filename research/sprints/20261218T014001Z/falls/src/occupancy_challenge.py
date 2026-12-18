"""B08f. Condition on the number of responses and test illustrative selection models.
Python 3.9+. Only candidate aggregate margins are enumerated. No survey data imported.
"""
from math import comb,prod,inf
import itertools,csv
from functools import lru_cache
from pathlib import Path
from collections import defaultdict
from occupancy import designs,weights,slots

def margins(h):
    # All compatible tables of filled report count by injured report count in one stratum.
    for a in designs(sum(h),h):
        z=h[0]-a[0]
        for z1 in range(z+1):
            for z2 in range(z-z1+1):
                z3=z-z1-z2
                for two2 in range(h[2]+1):
                    two3=h[2]-two2
                    ones=(a[1]-z1,a[2]-z2-two2,a[3]-z3-two3-h[3])
                    if min(ones)<0 or sum(ones)!=h[1]:continue
                    k=(0,ones[0],ones[1]+2*two2,ones[2]+2*two3+3*h[3])
                    assert sum(k)==sum(i*n for i,n in enumerate(h))
                    yield a,k,z3
def rising(a,b):
    return prod(range(a,a+b))
@lru_cache(None)
def poly(d,n,ab):
    # Exact integer coefficients, after cancelling common factors within each class.
    w=[comb(d,j)*(rising(ab[0],j)*rising(ab[1],d-j) if ab else 1) for j in range(d+1)]
    # count coefficients of all assignments, zero untouched, one untouched
    row=[(1,1,0)]
    for _ in range(n):
        nxt=[[0,0,0] for j in range(len(row)+d)]
        for k,(den,u,v) in enumerate(row):
            for j,weight in enumerate(w):
                r=nxt[k+j]
                r[0]+=weight*den
                if j:r[1]+=weight*u
                r[2]+=weight*(v if j else u)
        row=nxt
    return row
def prob(p,ab=None):
    # Probability at most one person with zero injuries given the number
    # of observed injuries in each size and optionally frequency stratum.
    u,v=1.,0.
    for a,k in p:
        for d,n in enumerate(a):
            den,first,second=poly(d,n,ab)[k[d]]
            if not ab:assert den==comb(d*n,k[d])
            u,v=u*(first/den),v*(first/den)+u*(second/den)
    return u+v
def plus(a,b):return tuple(x+y for x,y in zip(a,b))
def analyze():
    out=[];combos=set()
    f=list(margins((0,17,22,3)));i=list(margins((1,10,2,0)))
    for (a,k,z),(b,m,h) in itertools.product(f,i):
        t=plus(a,b);q=plus(k,m)
        if slots(t)!=153:continue
        combos.add(t)
        p=[(t,q)];s=[(a,k),(b,m)]
        den,u,v=poly(3,t[3],None)[q[3]]
        out.append(dict(all_triples=t[3],injured_events_in_triples=q[3],untouched_triples=z+h,
                 triple_tail=(u+v*(z+h))/den,
                 pooled_by_number=prob(p),frequency_by_number=prob(s),
                 pooled_by_number_beta54=prob(p,(5,4)),frequency_by_number_beta54=prob(s,(5,4)),
                 pooled_by_number_beta11=prob(p,(1,1)),frequency_by_number_beta11=prob(s,(1,1))))
    return out,combos
def apply_selection(a):
    # Tilt the count for each assignment by lambda^number of people with an injury
    # at a fixed total of 84/153. A conditional sensitivity parameter only.
    tot=slots(a)
    cur={(0,0):1}
    used=0
    for d,n in enumerate(a):
        for _ in range(n):
            used+=d
            nxt=defaultdict(int)
            for (k,z),v in cur.items():
                for i in range(d+1):
                    if k+i<=84<=k+i+tot-used:nxt[k+i,z+(i==0)]+=v*comb(d,i)
            cur=nxt
    coeff=[cur[84,i] for i in range(56)]
    assert sum(coeff)==comb(153,84) and tuple(coeff[:3])==weights(a,84)
    def p(t):
        return (coeff[0]+coeff[1]/t)/sum(v/t**i for i,v in enumerate(coeff))
    r=dict(P1=p(1),P2=p(2),P4=p(4),P8=p(8))
    for q in [.05,.5]:
        lo,hi=1.,10000.
        assert p(lo)<q<p(hi)
        for _ in range(56):
            m=(lo+hi)/2
            if p(m)<q:lo=m
            else:hi=m
        r['lambda_at_'+str(q)]=hi
    return r
def main():
    rows,combos=analyze()
    summaries=[]
    for name,data in [('hidden_table',rows),('selection',[apply_selection(x) for x in sorted(combos)])]:
        for field in data[0]:
            vals=[x[field] for x in data]
            summaries.append(dict(analysis=name,feasible=len(data),metric=field,lower=f'{min(vals):.10g}',upper=f'{max(vals):.10g}'))
    dest=Path(__file__).resolve().parents[1]/'results'
    dest.mkdir(exist_ok=True,parents=True)
    with (dest/'occupancy_challenge.csv').open('w',newline='') as file:
        w=csv.DictWriter(file,fieldnames=list(summaries[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(summaries)
if __name__=='__main__':main()
