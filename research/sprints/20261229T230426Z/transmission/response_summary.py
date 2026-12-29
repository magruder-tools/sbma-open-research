"""For local use only on reviewed, same-muscle repeated-response data.
No file reading, storage or transmission. Returns descriptive aggregate values.
One pair of CMAP amplitudes per participant. Results can contain small cells.
"""
from decimal import Decimal
import numpy as np
from scipy.stats import rankdata, spearmanr

def summarize(first, later, *, independent_baseline=None):
    """Use amplitudes in mV from the same recording. Keep rises, falls and zeros.
    An optional independently measured baseline replaces the predictor, never the divisor.
    Do not include identifiers. Handle missing data before use and record exclusions.
    """
    a=np.asarray(first,dtype=float)
    b=np.asarray(later,dtype=float)
    x=a if independent_baseline is None else np.asarray(independent_baseline,dtype=float)
    if a.ndim!=1 or a.shape!=b.shape or x.shape!=a.shape or a.size<2:
        raise ValueError('Require three compatible vectors, or two when no independent baseline')
    if not np.isfinite([a,b,x]).all() or min(a)<=0 or min(x)<=0 or min(b)<0:
        raise ValueError('Require finite amplitudes with positive baselines and nonnegative later values')
    n=a.size
    # Interpret supplied measurement precision as decimal. This avoids a spurious
    # >5% fall for a first value of 1.00 and a later value of 0.95.
    aa=[Decimal(str(float(t))) for t in a]
    dd=[u-Decimal(str(float(t))) for u,t in zip(aa,b)]
    d=np.array([float(v) for v in dd])
    p=np.array([float(100*v/u) for v,u in zip(dd,aa)])
    if not np.isfinite(p).all():raise ValueError('Nonfinite percentages')
    z=rankdata(x)-(n+1)/2
    scale=n*(n*n-1)/12
    masks={'rise':d<0,'unchanged':d==0,'fall':d>0}
    ans=dict(n=n,independent=independent_baseline is not None,
             gt5=sum(100*v>5*u for v,u in zip(dd,aa)),
             gt10=sum(100*v>10*u for v,u in zip(dd,aa)),
             mean_first_mv=float(a.mean()),mean_later_mv=float(b.mean()),
             mean_signed_fall_mv=float(d.mean()),mean_signed_fall_pct=float(p.mean()))
    ans.update({k:int(g.sum()) for k,g in masks.items()})
    between=None
    for label,v in [('pct',p),('mv',d)]:
        y=rankdata(v)-(n+1)/2
        den=np.linalg.norm(z)*np.linalg.norm(y)
        u={}
        h=0.
        for k,g in masks.items():
            m=y[g].mean() if g.any() else 0.
            h+=z[g].sum()*m/scale
            u[k]=float(z[g]@(y[g]-m)/scale)
        if between is not None:assert np.isclose(h,between)
        between=h
        u['direction']=float(h)
        f=scale/den if den else None
        val=sum(u.values())*f if f is not None else None
        if val is not None:assert np.isclose(val,spearmanr(x,v).statistic)
        ans[label]=dict(terms=u,tie_factor=None if f is None else float(f),
                        spearman=None if val is None else float(val))
    return ans

if __name__=='__main__':
    # Synthetic tests. Zero change and predictor ties are allowed.
    a=np.array([2.,4.,4.,5.,6.,8.,10.,12.])
    b=np.array([1.,4.,5.,4.5,5.,9.,10.,11.])
    for c in (a,None,a[::-1]):
        t=summarize(a,b,independent_baseline=c)
        assert t['rise']==t['unchanged']==2 and t['fall']==4
        assert t['gt10']==2 and t['gt5']==4
    assert summarize([1.,2.],[.95,1.8])["gt5"]==1
    assert summarize([1.,2.],[.95,1.8])["gt10"]==0
    assert summarize(a,a)['mv']['spearman'] is None
    assert summarize(a,a+1)['pct']['spearman'] is not None
    assert summarize(a,a+1)['mv']['spearman'] is None
    for q in ([0.,2.],[float('nan'),3.],[1.,2.,3.]):
        try:summarize(q,[1.,2.])
        except ValueError:pass
        else:raise RuntimeError('invalid input accepted')
    print('Synthetic response summaries and domain checks passed')
