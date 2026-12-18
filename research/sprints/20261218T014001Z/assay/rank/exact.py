"""R01. Finite-sample limits on tied Spearman tests. No biomarker or imaging data."""
import itertools,math,csv
from collections import Counter
from pathlib import Path
ROOT=Path(__file__).resolve().parent
N=14


def scores(n,k,distinct):
    # Centered ranks times two. The last k are above the threshold.
    low=[-k]*(n-k)
    high=list(range(n-2*k+1,n+1,2)) if distinct else [n-k]*k
    assert sum(low+high)==0 and len(high)==k
    return low+high


def save(name,rows):
    with open(ROOT/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def exact(n,k,distinct):
    a=scores(n,k,distinct)
    u=[i-a[0] for i in a[-k:]]
    y=list(range(1-n,n,2))
    hist=Counter()
    for sel in (itertools.permutations(y,k) if distinct else itertools.combinations(y,k)):
        hist[abs(sum(t*v for t,v in zip(u,sel)))]+=1
    denom=math.sqrt(sum(g*g for g in a)*sum(g*g for g in y))
    assert hist[max(hist)]==2
    count=sum(hist.values())
    assert count==(math.perm(n,k) if distinct else math.comb(n,k))
    assert abs(max(hist)/denom-math.sqrt(sum(g*g for g in a)/sum(g*g for g in y)))<1e-12
    out=dict(n=n,k=k,above='distinct' if distinct else 'one_level',arrangements=count,
             max_rho=max(hist)/denom,smallest_p=2/count)
    for tests in [1,40,320]:
        more=0
        cutoff=None
        for level in sorted(hist,reverse=True):
            if 20*tests*(more+hist[level])>count:break
            more+=hist[level]
            cutoff=level/denom
        out['pass_'+str(tests)]=more
        out['min_rho_'+str(tests)]=cutoff
    return out


def tied(n,k):
    # For each possible ordered partition of the outcome ranks, assign
    # distinct above-limit observations in best and worst rank order.
    a=scores(n,k,True)
    den=math.perm(n,k)
    count=Counter()
    largest_spearman=0.
    least=den
    sides=0
    for mask in range(1,1<<(n-1)):
        ends=[i+1 for i in range(n-1) if mask>>i&1]+[n]
        y=[]
        start=0
        for last in ends:
            y.extend([start+last-n]*(last-start))
            start=last
        high=sum(t*v for t,v in zip(a,y))
        low=-sum(t*v for t,v in zip(a,y[::-1]))
        assert high>0 and low>0
        def ways(sel):
            sizes=Counter(y)
            return math.prod(math.perm(sizes[b],v) for b,v in Counter(sel).items())
        nr=(ways(y[-k:]) if high>=low else 0)+(ways(y[:k]) if low>=high else 0)
        if max(high,low)==low:sides+=1
        count[1]+=20*nr<=den
        count[40]+=800*nr<=den
        count[320]+=6400*nr<=den
        least=min(least,nr)
        largest_spearman=max(largest_spearman,max(high,low)/math.sqrt(sum(t*t for t in a)*sum(t*t for t in y)))
    return dict(n=n,k=k,nonconstant_patterns=(1<<(n-1))-1,min_extreme_arrangements=least,
              least_p=least/den,largest_abs_rho=largest_spearman,
              patterns_permit_nominal=count[1],patterns_permit_40=count[40],patterns_permit_320=count[320])


if __name__=='__main__':
    rows=[exact(N,k,d) for k in range(1,7) for d in (True,False)]
    for r in rows:print(r['k'],r['above'],r['max_rho'],r['smallest_p'],r['pass_40'],r['pass_320'])
    save('attainable.csv',rows)
    perms=[tied(N,k) for k in range(1,5)]
    for r in perms:print(*r.values())
    save('tie_patterns.csv',perms)
