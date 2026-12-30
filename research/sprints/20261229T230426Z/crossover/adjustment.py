"""Aggregate, period-one ANCOVA and planning scenarios. No fitted pilot data used for treatment advice."""
from tables import *
from changes import ci
from scipy.stats import f,t,nct,ncf
from scipy.optimize import brentq

def stats(x):
    # x is treatment, baseline/follow-up/change, mean/SD. n=10 in each arm.
    sx,sy,sd=x[:,:,1].T
    a,b=x[:,0,0],x[:,1,0]
    xx,yy=9*sx*sx,9*sy*sy
    xy=(xx+yy-9*sd*sd)/2
    assert (xy**2<=xx*yy+1e-8).all()
    pooled=xy.sum()/xx.sum()
    slope=xy/xx
    beta=np.diff(b)[0]-pooled*np.diff(a)[0]
    rss=yy.sum()-pooled*xy.sum()
    mse=rss/17
    se=math.sqrt(mse*(.2+np.diff(a)[0]**2/xx.sum()))
    lo,hi,pp=ci(beta,se,17)
    # Alternative with arm-specific slopes, compared at overall baseline.
    adj=b+slope*(a.mean()-a)
    resid=yy-slope*xy
    variances=resid/8*(.1+(a-a.mean())**2/xx)
    dfe=8*variances.sum()**2/(variances@variances)
    alt=np.diff(adj)[0]
    altl,alth,altp=ci(alt,math.sqrt(variances.sum()),dfe)
    return dict(slope_control=slope[0],slope_active=slope[1],pooled_slope=pooled,
             residual_sd=math.sqrt(mse),estimate=beta,L=lo,H=hi,p=pp,
             unequal_slope_estimate=alt,unequal_L=altl,unequal_H=alth,unequal_p=altp)

def power(n,sd,delta):
    # Equal allocation, independent normal arms with fixed variance parameter and estimated pooled variance.
    cutoff=t.ppf(.975,n-2)
    ncp=delta*math.sqrt(n)/2/sd
    ans=1-ncf.cdf(cutoff**2,1,n-2,ncp**2)
    assert np.isfinite(ans)
    if ncp<4:
        alt=nct.cdf(-cutoff,n-2,ncp)+nct.sf(cutoff,n-2,ncp)
        assert abs(ans-alt)<1e-9
    return ans

def run(cache,out):
    x=read(cache)
    rows=[]
    for name,(p,*_) in x.items():
        rows.append(dict(endpoint=name,**stats(p[:,0])))
    save(out,'period1_ancova',rows)
    p,_,prior,_,_,_=x['ALSFRS_R']
    values={'first_period_change':np.sqrt(np.mean(p[:,0,2,1]**2)),
            'first_period_ancova':rows[6]['residual_sd'],
            'both_periods_marginal_changes':np.sqrt(np.mean(prior[:2,2,1]**2)),
            'unadjusted_first_endpoint':np.sqrt(np.mean(p[:,0,1,1]**2))}
    values.update({f'fixed_{s}':s for s in [.7,.9,1.0,1.25,1.5,2,3]})
    curves=[]
    for label,sd in values.items():
        for n in [54,60,68]:
            target=brentq(lambda z:power(n,sd,z)-.8,0,1.3*sd)
            for shift in [0,.15,.30,.40,.51,.60,.75,1.0]:
                prob=power(n,sd,shift)
                if not shift:assert abs(prob-.05)<1e-8
                curves.append(dict(scenario=label,n_total=n,sd=sd,delta=shift,two_sided_power=prob,delta_80pct=target))
    save(out,'parallel_sensitivity',curves)
if __name__=='__main__':run(*inputs())
