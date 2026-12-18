"""L11a,b,d. Arithmetic checks on published correlations. No participant data."""
import sys,hashlib
from pathlib import Path
import numpy as np
from scipy import stats
import pandas as pd

HASH='641e9fccc4efd1101c7bed6ae72eabba7533137f2e3cc1af883d5224e8f692fe'
LABELS=['estradiol','testosterone','mGFR','ERPF']


def load(path):
    p=Path(path)
    assert hashlib.sha256(p.read_bytes()).hexdigest()==HASH
    data=pd.read_excel(p,sheet_name=None)
    assert [k.split()[-1]for k in data]==LABELS
    for table in data.values():
        assert len(table)==7289 and table.AptName.is_unique
        assert table.columns[1].startswith('spearman_') and table.columns[2]=='p.value'
        assert np.isfinite(table.iloc[:,1:3].to_numpy(dtype=float)).all()
    return {k:v for k,v in zip(LABELS,data.values())}


def M(n):
    return (n**3-n)//6


def possible(maxn):
    # M(n) - sum(M(t)) is twice the centered sum of squares for midranks
    # with tie block sizes t summing to n. Allow every partition.
    dp=[{0}]
    ok={}
    for n in range(1,maxn+1):
        dp.append({M(t)+v for t in range(1,n+1) for v in dp[n-t]})
        if n>1:ok[n]={M(n)-v for v in dp[-1] if v<M(n)}
    return ok


def products(r,maximum,eps=1e-14):
    # With a,b equal to twice the centered SS, r = integer/(2*sqrt(a*b)).
    # Round |r| to 16 decimals and expand the interval by 5e-16 in addition
    # to eps. Endpoints and inclusive inequalities are handled as integers.
    scale=10**16
    v=int(round(abs(r)*scale))
    h=int(np.ceil(eps*scale))+5
    if v<=h:return None
    lo=4*(v-h)**2
    hi=4*(v+h)**2
    out=set()
    for k in range(1,2*maximum+1):
        q=k*k*scale*scale
        if q>hi*maximum*maximum:break
        a=(q+hi-1)//hi
        b=min(maximum*maximum,q//lo)
        if a<=b:out.update(range(a,b+1))
    return out


def feasible(r,sizes,eps):
    q=products(r,M(max(sizes)),eps)
    if q is None:return list(sizes)
    yes=[]
    for n,opts in sizes.items():
        for a in q:
            if a>M(n)**2:continue
            if any(a%x==0 and a//x in opts for x in opts):
                yes.append(n)
                break
    return yes


def test():
    # Check the necessary condition on synthetic ranks with and without ties.
    rng=np.random.default_rng(10403)
    for n in (7,14,21,43,44,46,47):
        for l in (3,6,10000):
            a=rng.integers(0,l,size=n)
            b=rng.integers(0,l,size=n)
            if len(set(a))<2 or len(set(b))<2:continue
            r=stats.spearmanr(a,b).statistic
            assert n in feasible(r,{n:possible(n)[n]},1e-14)


def grid(r,n):
    # Search for one common tie correction, treating proteins as untied.
    # The resulting step count is a necessary condition only.
    a=M(n)
    rr=r[:200]
    best=0
    t=None
    for j in range(0,a,800):
        loss=np.arange(j,min(j+800,a))
        z=rr[:,None]*2*np.sqrt(a*(a-loss))
        hits=(abs(z-np.rint(z))<1.e-7).sum(axis=0)
        if hits.max()>best:
            best=hits.max()
            t=int(loss[hits.argmax()])
    z=r*2*np.sqrt(a*(a-t))
    total=sum(abs(z-np.rint(z))<1.e-7)
    return t,total


def run(path,out):
    data=load(path)
    test()
    sizes=possible(47)
    report=[]
    check=[]
    for lab,d in data.items():
        r,p=d.iloc[:,1].to_numpy(float),d.iloc[:,2].to_numpy(float)
        ns=np.arange(3,101)
        delta=np.asarray([np.max(np.abs(stats.t.sf(abs(r)*np.sqrt((n-2)/(1-r*r)),n-2)*2-p))for n in ns])
        assert sum(delta<1e-12)==1
        n=int(ns[delta.argmin()])
        k,hits=grid(r,n)
        q=stats.false_discovery_control(p)
        common=set(sizes)
        for row,x in enumerate(r[:50],2):
            f=feasible(x,sizes,1e-14)
            common&=set(f)
            assert n in f
            check.append(dict(trait=lab,row=row,n_grid_min=min(f),n_grid_max=max(f),
                              passing_sizes='|'.join(map(str,f)),n_unique=len(f)))
        v=check[-50:]
        report.append(dict(trait=lab,nprobes=len(p),p_implied_n=n,max_p_gap=delta.min(),
            next_best_max_gap=sorted(delta)[1],tie_term=k,grid_hits=hits,
            reject_n43_or_below=sum(x['n_grid_min']>43 for x in v),
            force_at_least_n=sum(x['n_grid_min']>=n for x in v),
            first50_shared='|'.join(map(str,sorted(common))),p_lt05=sum(p<.05),
            p_min=p.min(),bh_min=q.min(),bh_lt05=sum(q<.05)))
        print(report[-1],flush=True)
    for lab,v in [('denominators',report),('first50',check)]:
        pd.DataFrame(v).to_csv(Path(out)/(lab+'.csv'),index=False,float_format='%.9g')


if __name__=='__main__':run(*sys.argv[1:])
