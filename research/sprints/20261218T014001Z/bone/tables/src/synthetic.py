"""Two expressly artificial sets of rank statistics at the same printed summaries.
Inputs are random categorical distributions used only as mathematical counterexamples.
No patient data. No individual values or group histograms are saved.
"""
import numpy as np
from scipy.stats import shapiro,mannwhitneyu
from repeat import allmoments
from aggregate import save

def explore(n,needed,rng):
    pool=np.arange(38,65)
    ans={}
    for _ in range(100):
        v=rng.dirichlet(np.full(len(pool),.6))
        a=rng.multinomial(n,v,size=200)
        m=rng.integers(-1,2,size=(len(a),1))
        # center and scale random draws followed by rounding to a discrete score
        y=np.repeat(np.tile(pool,len(a)),a.ravel()).reshape(-1,n).astype(float)
        y-=y.mean(1,keepdims=True)
        scales=y.std(axis=1,keepdims=True,ddof=1)
        mean,sd=(49.5,3.2) if n==18 else (47.96,4.3)
        x=np.rint(y/np.maximum(scales,.1)*sd+mean+.01*m).astype(int)
        for z,s,q in zip(x,x.sum(axis=1),(x*x).sum(axis=1)):
            if (s,q) in needed and z.min()>=38 and z.max()<=65:
                ans.setdefault((s,q),[]).append(z)
    return ans
def run():
    rng=np.random.default_rng(181225)
    candidates=list(allmoments())
    a=explore(18,{v[:2] for v in candidates},rng)
    b=explore(86,{v[2:] for v in candidates},rng)
    for target in candidates:
        xx=a.get(target[:2],[]);yy=b.get(target[2:],[])
        if len(xx)<4 or len(yy)<4:continue
        examples={}
        for x in xx[:40]:
            for y in yy[:80]:
                if min(shapiro(x).pvalue,shapiro(y).pvalue)>=.05:continue
                r=mannwhitneyu(x,y,alternative='two-sided',method='asymptotic')
                p=r.pvalue
                if p<.05 or p>.2:
                    key='below' if p<.05 else 'above'
                    examples[key]=dict(example=key,positive_mean=x.mean(),positive_sd=x.std(ddof=1),
                         negative_mean=y.mean(),negative_sd=y.std(ddof=1),total_mean=np.r_[x,y].mean(),
                         total_sd=np.r_[x,y].std(ddof=1),U=r.statistic,two_sided_p=p)
                    if len(examples)==2:
                        save('synthetic_ranks',list(examples.values()))
                        return
    raise ValueError('No counterexample in this search')
if __name__=='__main__':run()
