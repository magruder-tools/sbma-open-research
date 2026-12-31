"""Exploratory matched contrasts outside all 46 jointly selected targets."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr
import sys
from controls import combined
from core import ROOT,save

def choose(s,exposure,nuisance,caliper,match_se):
    # Compare top and bottom thirds on ranks within a measurement panel.
    # Accept similar positions in the other ranking, matched without replacement.
    s=s.sort_values('Protein')
    e=s[exposure].rank(pct=True)
    rank=s[nuisance].rank(pct=True)
    high=e>2/3
    low=e<=1/3
    def gap(x):
        return abs(x[high].to_numpy()[:,None]-x[low].to_numpy()[None,:])
    w=gap(rank)
    usable=w<=caliper+1e-10
    if match_se:
        precision=gap(s.se_diff.rank(pct=True))
        usable&=(precision<=.20+1e-10)
        w=w+precision
    i,j=linear_sum_assignment(np.where(usable,w,10000.))
    keep=usable[i,j]
    u=s[high].iloc[i[keep]]
    v=s[low].iloc[j[keep]]
    return pd.DataFrame({'panel':s.panel.iloc[0],
        'higher':u.Protein.to_numpy(),'lower':v.Protein.to_numpy(),
        'gap_difference':u['diff'].to_numpy()-v['diff'].to_numpy(),
        'z_difference':u.z_diff.to_numpy()-v.z_diff.to_numpy(),
        'exposure_difference':u[exposure].to_numpy()-v[exposure].to_numpy(),
        'matched_distance':abs(u[nuisance].to_numpy()-v[nuisance].to_numpy())})

def pair_tests(a,out):
    rows=[]
    pairs=[]
    pool=a[a.elig&a.score_ok&~a.joint]
    for e,n in [('beta_D','cells'),('cells','beta_D')]:
        for eps,se in [(.05,False),(.10,False),(.05,True)]:
            v=pd.concat([choose(s,e,n,eps,se) for _,s in pool.groupby('panel')],ignore_index=True)
            assert len(set(v.higher)|set(v.lower))==2*len(v)
            if eps==.05 and not se:pairs.append(v.assign(feature=e))
            for group,w in [('new',v[v.panel.str.endswith('_II')]),('earlier',v[~v.panel.str.endswith('_II')]),('all',v)]:
                rows.append(dict(group=group,feature=e,match=n,caliper=eps,also_precision=se,pairs=len(w),
                  panels=w.panel.nunique(),positive=(w.gap_difference>0).sum(),
                  median_gap_difference=w.gap_difference.median(),mean_gap_difference=w.gap_difference.mean(),
                  positive_z=(w.z_difference>0).sum(),median_z_difference=w.z_difference.median(),
                  median_feature_difference=w.exposure_difference.median(),median_matched_distance=w.matched_distance.median()))
    save(out,'pairs',rows)
    save(out,'pair_names',pd.concat(pairs)[['feature','panel','higher','lower','gap_difference','z_difference']])

def alternatives(a,out):
    # Cross-assay associations on exactly the same complete-case sets.
    rows=[]
    for group,sel in [('overall',~a.seed),('earlier',~a.new),('new',a.new)]:
        for label,v,match in [('expH','beta_H',a.exp_ok),('expFTC','beta_FTC',a.exp_ok),
                ('SomaH','soma_H',a.clean_id),('SomaH_one','soma_H',a.clean_id&(a.probes==1)),
                ('SomaFTC','soma_FTC',a.clean_id),('time18','delay18',~a.seed),
                ('room24_selected','room24',a.clean_id)]:
            s=a.loc[sel&match&a.score_ok&a.elig].dropna(subset=[v])
            if len(s)<12:continue
            def rho(k,l):
                return spearmanr(s[k],s[l]).statistic
            rows.append(dict(scope=group,other=label,shared=len(s),Davies_gap=rho('beta_D','diff'),other_gap=rho(v,'diff'),
                             Davies_other=rho('beta_D',v),cells_other=rho('cells',v)))
    save(out,'alternatives',rows)

if __name__=='__main__':
    assert __debug__
    dest=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'results'
    a=combined(sys.argv[1])
    pair_tests(a,dest)
    alternatives(a,dest)
