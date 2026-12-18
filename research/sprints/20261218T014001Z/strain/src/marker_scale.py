"""X13b. Illustrative scale checks, post hoc and conditional on observed marker totals."""
import numpy as np,pandas as pd
import sys,math
from scipy.special import gammaln
from pathlib import Path
from extension import root,write
def run(out):
    assert root!=out and root not in out.parents
    obs=pd.read_csv(out/'x13_support.csv').query("block=='combined'")
    rates=pd.read_csv(root/'results'/'x12_symmetry.csv')
    rows=[];z=[]
    for key in ['GFP','hAR','longGFP','mAr']:
        p=obs[obs.panel==key].groupby('group').either
        for r in rates.itertuples():
            for g in ['D','T']:
                scale=getattr(r,g+'_per_library')*p.size()[g]
                lam=scale*p.mean()['W']
                k=p.sum()[g]
                rows.append(dict(panel=key,filter=r.filter,target=g,observed=k,W_mean=p.mean()['W'],expected=lam,
                        ln_Pr_observed=k*math.log(lam)-lam-gammaln(k+1),p_zero=math.exp(-lam)))
    t=obs[obs.group=='T'].pivot(index='run',columns='panel',values='either')
    t['equal']=1
    assert len(t)==5
    for exposure in ['equal','hAR','mAr']:
        for run in t.index:
            y=t.GFP.drop(run)
            m=t[exposure].drop(run)
            actual=t.loc[run,'GFP']
            shares=t.loc[run,exposure]/t[exposure].sum()
            mu=y.sum()*t.loc[run,exposure]/m.sum()
            # Between-library method of moments on independent rate estimates.
            vals=y/m
            mean=vals.mean()
            alpha=max(0.,(vals.var()-mean*(1/m).mean())/mean**2)
            mu_het=mean*t.loc[run,exposure]
            p0=math.exp(-math.log1p(alpha*mu_het)/alpha) if alpha else math.exp(-mu_het)
            z.append(dict(held_out=run,exposure=exposure,observed=actual,estimated_expected=mu,
                           known_total_P0=(1-shares)**t.GFP.sum(),heterogeneous_mean=mu_het,alpha=alpha,heterogeneous_P0=p0))
    write(rows,out/'x13_scale.csv');write(z,out/'x13_zero.csv')
if __name__=='__main__':run(Path(sys.argv[1]).resolve())
