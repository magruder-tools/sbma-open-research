"""ALSFRS-R independent verification with whole-number baseline and follow-up scores.
Emit aggregate extrema only. The screening window is a sensitivity scenario.
"""
from tables import *
from counts import moment,hists
from functools import lru_cache
from itertools import permutations,product
from scipy.stats import fisher_exact

def baseline_info(changes,period):
    # Conditional on an integer score in [0,48], test whether a change histogram
    # admits published baseline and follow-up sums and squares. Equal changes
    # are indistinguishable. Check all possible numbers above or below a window.
    (s,q),(se,qe),(sd,qd)=[moment(10,*v)[0] for v in period]
    assert s+sd==se and sum(changes)==sd and sum(d*d for d in changes)==qd
    assert not (qe-q-qd)%2
    w=(qe-q-qd)//2
    y=tuple(sorted(changes,key=lambda a:(-abs(a),a)))
    sy=[sum(y[i:]) for i in range(11)]
    yy=[sum(t*t for t in y[i:]) for i in range(11)]
    @lru_cache(None)
    def dp(j,s,q,w,lb):
        n=10-j
        if n==0:
            return {(0,0,0)} if s==q==w==0 else set()
        if n*q<s*s or s<0 or q<0 or s>48*n or q>48*s or (q-s)%2:return set()
        if (n*w-s*sy[j])**2>(n*q-s*s)*(n*yy[j]-sy[j]**2):return set()
        # Individual extreme value given two moments.
        d=math.isqrt((n-1)*(n*q-s*s))
        a=y[j];r=set()
        for b in range(max(lb,0,-a,(s-d+n-1)//n),min(48,48-a,(s+d)//n)+1):
            v=dp(j+1,s-b,q-b*b,w-b*a,b if n>1 and a==y[j+1] else 0)
            if 24<=b<=42:
                r.update((m+1,g+int(a>0),t+a) for m,g,t in v)
            else:r.update(v)
        return r
    out=dp(0,s,q,w,0)
    dp.cache_clear()
    return out

def combinations(p,m,ss=None):
    # Independent Python check over permutations. Iterating two signs here
    # uses the histogram as a constraint and does not identify respondents.
    sol=set()
    for a in hists(*p):
        for b in hists(*m):
            for v in set(permutations(b)):
                d=tuple(y-x for x,y in zip(a,v));q=sum(i*i for i in d)
                if ss is not None and ss!=q:continue
                sol.add((q,tuple(sorted(d)),a,b))
    return sol

def run(cache,out):
    p,_,q,main,_,_=read(cache)['ALSFRS_R']
    def cand(n,v):
        choices=moment(n,*v)
        assert len(choices)==1,choices
        return choices[0]
    for j in (0,1):
        for k in [0,1]:
            assert all(cand(20,main[j,k])[l]==sum(cand(10,p[j,t,k])[l] for t in (0,1)) for l in (0,1))
    a,b,c,d=[cand(10,p[j,t,2]) for j in (0,1) for t in (0,1)]
    ep,em,ed=[cand(5,q[j,0]) for j in range(3)]
    nd=cand(15,q[2,1])
    def remove(group,prev):return (5,group[0]-prev[0],group[1]-prev[1])
    H=combinations((5,*ep),(5,*em),ed[1])
    A=combinations(remove(b,ep),remove(c,em))
    B=combinations((10,*a),(10,*d))
    @lru_cache(None)
    def check(v,arm,t):
        return baseline_info(v,p[arm,t])
    cross=set();elig=set();nominal=set();pvals=set()
    for h,x,y in product(H,A,B):
        if x[0]+y[0]!=nd[1]:continue
        cases=(y[2],tuple(sorted(h[2]+x[2])),tuple(sorted(h[3]+x[3])),y[3])
        g=[check(u,j//2,j%2) for j,u in enumerate(cases)]
        if not all(g):continue
        # Apply the newer 24-42 score window at first treatment baseline only.
        for (np_,gp,sp),(nm,gm,sm) in product(g[0],g[2]):
            elig.add((np_,gp,sp,nm,gm,sm))
        z=h[1]+x[1]+y[1]
        win=sum(i>0 for i in z);loss=sum(i<0 for i in z)
        pvals.add(min(1,2*sum(math.comb(win+loss,i) for i in range(min(win,loss)+1))/2**(win+loss)))
        cross.add((win,loss,sum(i==0 for i in z),sum(i>=2 for i in z),sum(i<=-2 for i in z)))
        nominal.add(tuple(sum(v>0 for v in w) for w in cases))
    assert cross and elig
    result=[]
    for j,k in enumerate(['more_gain_on_M','more_gain_on_P','equal','ahead_M_ge2','ahead_P_ge2']):
        result.append(dict(comparison=k,minimum=min(v[j] for v in cross),maximum=max(v[j] for v in cross)))
    result.append(dict(comparison='descriptive_sign_p',minimum=min(pvals),maximum=max(pvals)))
    for j,k in enumerate(['P1_gain','P2_gain','M1_gain','M2_gain']):
        result.append(dict(comparison=k,minimum=min(v[j] for v in nominal),maximum=max(v[j] for v in nominal)))
    assert all(x[2]==4 and x[0]==0 for x in nominal)
    save(out,'baseline_check',result)
    rows=[]
    for n in sorted({v[3] for v in elig}):
        data=[u for u in elig if u[3]==n]
        assert all(u[:3]==(10,0,-3) for u in data)
        diff=[u[5]/n-u[2]/u[0] for u in data]
        rows.append(dict(eligible_M=n,eligible_P=10,M_gains_min=min(v[4] for v in data),
                    M_gains_max=max(v[4] for v in data),P_gains=0,change_diff_min=min(diff),change_diff_max=max(diff)))
    save(out,'window',rows)
    print(result,rows)
if __name__=='__main__':run(*inputs())
