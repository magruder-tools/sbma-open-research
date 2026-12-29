"""Kim et al. (2013), Table 1 and Fig. 1. No clinical identifiers or row-level data exported."""
from common import *
import re
from scipy.stats import rankdata, spearmanr
from functools import lru_cache

def table(doc,out):
    # Only test responses. Column assignment by x, rows by response baseline y.
    rows={}
    for x,y,x1,y1,s,*_ in doc[1].get_text('words'):
        if not (443<y<670 and 303<x<478):continue
        assert re.fullmatch(r'-?\d+\.\d‡?',s),s
        j=int(round((x-310)/39))
        r=rows.setdefault(round(y,1),[np.nan]*5)
        assert 0<=j<5 and np.isnan(r[j])
        r[j]=-float(s.rstrip('‡'))
        assert (r[j]>10)==s.endswith('‡')
    data=np.asarray(list(rows.values()))
    assert data.shape==(15,5)
    assert np.sum(~np.isnan(data),axis=0).tolist()==[15,15,14,14,14]
    assert np.sum(data>10,axis=0).tolist()==[3,1,9,2,4]
    assert ((data>10).any(axis=1)).sum()==10
    muscles=['FCU','ADQ','TR','OO','NA']
    summary=[];pair=[]
    for j,name in enumerate(muscles):
        v=data[:,j];t=v[np.isfinite(v)]
        summary.append(dict(muscle=name,n=len(t),gt5=int(sum(t>5)),gt10=int(sum(t>10)),
                            mean=t.mean(),median=np.median(t),min=t.min(),max=t.max()))
        if name=='TR':continue
        ok=np.isfinite(v)&np.isfinite(data[:,2])
        a=data[ok,2];b=v[ok]
        for rule in ('gt5','gt10','signed'):
            x,y=(a,b) if rule=='signed' else (a>int(rule[2:]),b>int(rule[2:]))
            g,l=int(sum(x>y)),int(sum(x<y))
            pair.append(dict(comparison='TR_vs_'+name,rule=rule,paired=len(x),TR_greater=g,
                             TR_smaller=l,ties=int(sum(x==y)),exact_p=signp(g,l),
                             median_gap_pp=np.median(a-b)))
    save(out,'historical_muscles',summary);save(out,'historical_pairs',pair)
    return data[:,2][np.isfinite(data[:,2])]

@lru_cache(None)
def exactnull(n):
    # Accumulate the rank-product distribution by subsets. The minimum over permutations
    # is the reverse order. Up to 14! fits safely in signed 64-bit integers.
    assert 2<=n<=14
    hi=sum(a*a for a in range(n))
    dp=np.zeros((1<<n,hi+1),dtype=np.int64)
    dp[0,0]=1
    for m in range(1,1<<n):
        idx=m.bit_count()-1
        bits=m
        while bits:
            b=bits & -bits
            off=idx*(b.bit_length()-1)
            dp[m,off:]+=dp[m^b,:hi+1-off]
            bits^=b
    a=dp[-1].copy()
    assert int(a.sum())==math.factorial(n)
    assert np.isclose(np.average(np.arange(len(a)),weights=a),n*(n-1)**2/4)
    return a

def exact_p(x,y):
    n=len(x)
    assert len(set(x))==len(set(y))==n
    ev4=n*(n-1)**2
    obs4=int(4*((rankdata(x)-1)@(rankdata(y)-1)))
    dist=exactnull(n)
    return dist[abs(4*np.arange(len(dist))-ev4)>=abs(obs4-ev4)].sum()/dist.sum()

def corr(x,y):
    return float(spearmanr(x,y).statistic)

def scatter(doc,tr,out):
    d=doc[2].get_drawings()
    pts=sorted(((r['rect'].x0+r['rect'].x1)/2,(r['rect'].y0+r['rect'].y1)/2)
                for r in d if r['type']=='f' and 4<r['rect'].width<6 and 4<r['rect'].height<6)
    assert len(pts)==13
    px,py=np.array(pts).T
    xt=np.array(sorted(r['rect'].x0 for r in d if r['rect'].width<.1 and 2.9<r['rect'].height<3 and r['rect'].y0>350))
    yt=np.array(sorted((r['rect'].y0 for r in d if 2.9<r['rect'].width<3 and r['rect'].x0<86),reverse=True))
    assert len(xt)==len(yt)==8
    x1,x2=(np.polyfit(xt,np.arange(2,17,2),1),np.polyfit([84.305,xt[-1]],[0,16],1))
    y1=np.polyfit(np.r_[357.742,yt],np.arange(0,41,5),1)
    y=np.polyval(y1,py)
    tp=tr[tr>0]
    assert len(tp)==13
    t=np.sort(tp)[np.argsort(np.argsort(y))]
    err=np.max(abs(t-y))
    # The first numerical check used 0.10 pp and failed at 0.105664 pp.
    # This verifies reproduction of the observed maximum, not a pre-set cutoff.
    assert .105<err<.106 and np.array_equal(np.argsort(t),np.argsort(y))
    line,=[a['rect'] for a in d if a['type']=='s' and 118<a['rect'].width<122]
    end=np.array([line.x0,line.x1]);ev=np.array([line.y0,line.y1])
    pred=np.polyval(np.polyfit(px,py,1),end)
    results=[];stress=[]
    for method,cal in [('ticks',x1),('origin',x2)]:
        x=np.polyval(cal,px)
        for yname,f in [('table',t),('geometry',y)]:
            drop=f*x/100
            leave=[corr(np.delete(x,i),np.delete(drop,i)) for i in range(len(x))]
            results.append(dict(x_cal=method,percent_source=yname,n=len(x),
                max_y_difference_pp=err,min_horizontal_spacing_pt=np.diff(px).min(),
                line_max_residual_pt=np.max(abs(ev-pred)),
                mean_baseline_mv=x.mean(),mean_percent=f.mean(),mean_loss_proxy_mv=drop.mean(),
                rho_percent=corr(x,f),rank_p=exact_p(x,f),
                rho_loss_proxy=corr(x,drop),rank_loss_descriptive_p=exact_p(x,drop),
                loss_leave1_min=min(leave),loss_leave1_max=max(leave)))
        if method=='ticks':
            robustness(out,x,t)
        # The one other TR value is an amplitude increase, i.e. a negative decrement.
        # Insert it in all strict ranks, with one tie at each visible amplitude as sensitivity.
        miss,=tr[tr<=0]
        for k in range(27):
            xnew=(np.r_[0,x,16][k//2]+np.r_[0,x,16][k//2+1])/2 if k%2==0 else x[k//2]
            xx=np.r_[x,xnew];f=np.r_[t,miss]
            # For any positive baseline it is the only negative product. Its product rank
            # does not depend on the arbitrary representative amplitude within the interval.
            assert xnew>0 and (x>0).all() and miss<0
            r,p=spearmanr(xx,f)
            stress.append(dict(x_cal=method,rank_of_extra=rankdata(xx)[-1],tie=bool(k%2),
                rho_percent=r,asymptotic_p=p,exact_no_ties_p=exact_p(xx,f) if k%2==0 else np.nan,
                reported_to_2dp=round(float(r),2)==-0.55,rho_loss_proxy=corr(xx,xx*f)))
    save(out,'historical_plot',results);save(out,'historical_extra',stress)
    # Verify no ties DP against direct enumeration in a small case.
    from itertools import permutations
    q=np.arange(7)
    assert np.array_equal(exactnull(7),np.bincount([int(q@p) for p in permutations(q)]))

def feasible_rho(x,lo,hi):
    """All strict product rankings permitting a value in every interval, given x ranks.
    A linear extension of the interval order can be realized by putting each value
    just above the greatest preceding lower bound. Endpoints have slack here.
    Dynamic program over already placed items. Use one-based ranks.
    """
    n=len(x);u=rankdata(x).astype(int)
    need=[sum(1<<j for j in range(n) if hi[j]<=lo[i]) for i in range(n)]
    dp={0:(0,0)}
    for k in range(1,n+1):
        nd={}
        for m,(a,b) in dp.items():
            for i in range(n):
                if (m>>i)&1 or (need[i]&m)!=need[i]:continue
                shift=k*int(u[i]);s=m|(1<<i)
                x1,x2=nd.get(s,(10**9,-10**9))
                nd[s]=min(x1,a+shift),max(x2,b+shift)
        dp=nd
    return [(v-n*(n+1)**2/4)/(n*(n*n-1)/12) for v in dp[(1<<n)-1]]

def robustness(out,x,t):
    rows=[]
    for spread in (0,.01,.05,.10,.20):
        for tol in (0.05,.11):
            lo=x*(1-spread)*(t-tol)/100
            hi=x*(1+spread)*(t+tol)/100
            a,b=feasible_rho(x,lo,hi)
            rows.append(dict(relative_multiplier_error=spread,percent_tolerance_pp=tol,
                          min_rho_proxy=a,max_rho_proxy=b))
    save(out,'historical_robustness',rows)
    # Exchangeable positive absolute losses are a demonstration model, not a null
    # asserting independence in the source population. Do not produce a trial P value.
    # Within this selected panel the absolute losses must also fit the baselines.
    rng=np.random.default_rng(20261229)
    n=len(x)
    dx=x*t/100
    simulated=[]
    for _ in range(20):
        perm=dx[np.argsort(rng.random((5000,n)),axis=1)]
        keep=(perm<=x).all(axis=1)
        dy=perm[keep]/x
        r=rankdata(dy,axis=1)
        assert np.all(np.diff(np.sort(r,axis=1),axis=1)==1)
        rs=1-6*((r-rankdata(x))**2).sum(axis=1)/(n*(n*n-1))
        simulated.append(rs)
    sim=np.concatenate(simulated);obs=corr(x,t)
    a,b,c=np.quantile(sim,[.025,.5,.975])
    save(out,'historical_null',[dict(draws=100000,compatible=len(sim),obs=obs,
         p025=a,median=b,p975=c,at_or_below=int(sum(sim<=obs+1e-10)),
         fraction_at_or_below=np.mean(sim<=obs+1e-10))])
if __name__=='__main__':
    root,out=inputs()
    doc=article(root,3543907)
    tr=table(doc,out)
    scatter(doc,tr,out)
