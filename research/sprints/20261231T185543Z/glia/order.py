"""What would smooth run-order drift have to do to the same-day comparisons?
Age-by-genotype and scan date form a saturated design over occupied cells.
Use residual variation within each cell to fit slopes, never pool the two groups.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
from scipy.stats import t as student
from scan_dates import weights,design
from cord_array import TAGS
from nuclei import save

SHOW='Uts2 Calca Calcb Vip neuropeptide5 Mid1 Grin1 Gria1 six displayed6 neuron_control myelin_control six_vs_neuron far3000 far3000_ideal adjacent'.split()

def slope(x,mask,z,w,y):
    # Coefficients for a single shared linear slope after removing cell means.
    # For local and remaining-cell slopes use only the selected cells.
    idx=np.flatnonzero(mask)
    u=x[idx]
    rank=np.linalg.matrix_rank(u)
    h=np.eye(len(idx))-u @ np.linalg.pinv(u)
    v=h @ z[idx]
    assert v @ v>1.e-7
    df=len(idx)-rank-1
    assert df>=2
    gamma=v/(v @ v)
    beta=gamma @ y[idx]
    se=np.sqrt(((h @ y[idx]-v[:,None]*beta)**2).sum(0)/df/(v @ v))
    half=student.ppf(.975,df)*se
    adjusted=w.copy()
    lag=w @ z
    adjusted[idx]-=lag*gamma
    assert np.isclose(adjusted @ z,0,atol=1e-10)
    assert np.allclose(adjusted @ x,w @ x)
    multiple=np.linalg.norm(adjusted)/np.linalg.norm(w)
    delta=adjusted @ y
    assert np.allclose(delta,w @ y-lag*beta)
    return df,rank,adjusted,multiple,beta,se,half,delta

def main(cache,out):
    t=pd.read_csv(Path(out)/'scan_dates.csv')
    x=design(t).to_numpy()
    yy=pd.read_csv(Path(cache)/'day.tsv.gz',sep='\t',keep_default_na=False)
    r=yy[yy.key.isin(SHOW)].copy()
    assert len(r)==3*len(SHOW) and not r.duplicated(['measure','key']).any()
    y=r[TAGS[:18]].to_numpy().T
    clock=pd.to_timedelta(t.header_time).dt.total_seconds()/3600
    elapsed=(clock-clock.groupby(t.day).transform('min')).to_numpy()[:18]
    axes={'queue_step':t.order.to_numpy(float)[:18],'hour':elapsed}
    observations=[];influence=[]
    for age,(raw,w,same,c) in weights(t).items():
        if same is None:continue
        occupied=(same!=0)
        assert (t.iloc[:18][occupied].day.nunique()==1 and np.allclose(same,w))
        obs=w @ y
        for clock,z in axes.items():
            gap=w @ z
            assert gap<0
            need=obs/gap
            for rule,mask in [('local',occupied),('remaining',~occupied),('pooled',np.ones(len(w),bool))]:
                df,rank,adj,mult,fit,se,half,delta=slope(x,mask,z,w,y)
                if rule=='pooled':
                    alt=np.r_[c,0] @ np.linalg.pinv(np.column_stack([x,z]))
                    assert np.allclose(adj,alt)
                for i,tag in enumerate(TAGS[:18]):
                    influence.append(dict(age=age,unit=clock,model=rule,tag=tag,position=z[i],baseline=w[i],
                           used_for_slope=bool(mask[i]),weight=adj[i]))
                for j,row in enumerate(r.itertuples()):
                    observations.append(dict(measure=row.measure,key=row.key,age=age,unit=clock,model=rule,
                       gap=gap,n_for_slope=mask.sum(),cells=rank,residual_df=df,
                       relative_sd=mult,original=2**obs[j],null_log2_slope=need[j],null_multiplier=2**need[j],
                       log2_slope=fit[j],se_slope=se[j],lo_slope=fit[j]-half[j],hi_slope=fit[j]+half[j],
                       contains_null_slope=bool(abs(fit[j]-need[j])<=half[j]),ratio_at_fit=2**delta[j]))
    save(out,'order_sensitivity',observations)
    save(out,'order_weights',influence)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    main(*sys.argv[1:])
