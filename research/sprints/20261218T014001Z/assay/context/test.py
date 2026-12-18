"""R11. Site-level discrepancy if every UCL measurement is detectable."""
from math import comb
from fractions import Fraction
import csv,itertools
from pathlib import Path

ROOT=Path(__file__).resolve().parent
def save(path,rows):
    with open(ROOT/path,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def all_low(m,n,u): # m low, n at NIH, u at UCL
    if m>n:return Fraction()
    return Fraction(comb(n,m),comb(n+u,m))


def worst(fail,u=19,v=12,n=15):
    # Condition on total lows by status, independent random site labels within strata.
    prob={i:all_low(i,n,u)*all_low(fail-i,n,v) for i in range(max(fail-n,0),min(n,fail)+1)}
    key=max(prob,key=prob.get)
    return prob[key],key


def check():
    # Assign site labels by direct enumeration on artificial small strata.
    for n,u,v in itertools.product(range(1,5),repeat=3):
        def make(m):
            return list(itertools.combinations(range(m+n),n))
        a,b=make(u),make(v)
        for m in range(1,2*n+1):
            mx=0
            for x in range(max(0,m-n),min(m,n)+1):
                x1=sum(set(range(x))<=set(k) for k in a)
                x2=sum(set(range(m-x))<=set(k) for k in b)
                mx=max(mx,Fraction(x1*x2,len(a)*len(b)))
            assert worst(m,u,v,n)[0]==mx


def row(m,u,v):
    p,k=worst(m,u,v)
    return dict(nih_low=m,ucl_cases=u,ucl_controls=v,nih_low_cases_at_max=k,
                exact=str(p),p=float(p),bonf40=float(min(1,p*40)),
                bonf2923=float(min(1,p*2923)),two_directions2923=float(min(1,p*5846)))


if __name__=='__main__':
    check()
    out=[row(m,u,v) for m in range(1,31) for u,v in [(19,12),(17,12),(15,12),(12,12),
                     (10,10),(8,8),(6,6),(5,5),(4,4),(3,3)]]
    save('coverage.csv',out)
    for r in out:
        if r['nih_low'] in [11,14] or r['ucl_cases']==19 and r['nih_low']<=15:print(*r.values())
    by=[]
    for m in [11,14]:
        for i in range(m+1):
            p=all_low(i,15,19)*all_low(m-i,15,12)
            by.append(dict(total_low=m,case_low=i,control_low=m-i,
                           conditional_p=float(p),both2923=float(min(1,p*5846))))
    save('allocations.csv',by)
    events=[]
    for u,v in [(19,12),(17,12),(12,12),(8,8),(4,4),(3,3)]:
        for m,nobs in [(14,235),(30,26)]:
            val=max(worst(t,u,v)[0] for t in range(m,31))
            events.append(dict(ucl_cases=u,ucl_controls=v,minimum_low=m,seen=nobs,
                               worst_probability=float(val),expected_at_most=2914*float(val),
                               upper_tail_at_most=min(1.,float(val)*2914/nobs)))
    save('multiple.csv',events)
