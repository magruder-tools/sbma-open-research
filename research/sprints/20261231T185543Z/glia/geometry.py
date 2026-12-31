"""Descriptive size dependence and an equal-radius geometric check.
Dimensionless g-ratios are distinct from an estimate of physical myelin thickness.
"""
from itertools import product,combinations,permutations
import numpy as np
import pandas as pd
import sys
from scipy.optimize import linear_sum_assignment
from myelin import read
from myelin_stress import worst
from nuclei import save

def comparable(x,y):
    delta=abs(np.log(x.area.to_numpy()[:,None]/y.area.to_numpy()))
    a,b=linear_sum_assignment(np.where(delta<=np.log(1.1),delta,1+max(len(x),len(y))*np.log(1.1)))
    keep=delta[a,b]<=np.log(1.1)
    return a[keep],b[keep]

def geometry(folder,out):
    d=read(folder,out)
    allrows=[]
    for region,v in d.groupby('region'):
        base=np.sqrt(v.area.median()/np.pi)
        cuts=np.quantile(v.area,[.2,.4,.6,.8])
        z=[]
        for (left,x),(right,y) in product(*[v[v.arm==a].groupby('name') for a in ['WT','97Q']]):
            a,b=comparable(x,y)
            rad=(x.area.to_numpy()[a]*y.area.to_numpy()[b])**.25/np.sqrt(np.pi)/base
            v0=x.g.to_numpy()[a];v1=y.g.to_numpy()[b]
            s0=rad*(1/v0-1);s1=rad*(1/v1-1)
            z.append(pd.DataFrame(dict(band=1+np.searchsorted(cuts,rad**2*base**2*np.pi),
                WT=left,AR=right,radius=rad,g_diff=v1-v0,control=s0,expanded=s1,difference=s1-s0)))
        t=pd.concat(z,ignore_index=True)
        for band in range(6):
            q=t[t.band==band] if band else t
            groups=q.groupby(['WT','AR'])
            vals=groups[['radius','g_diff','control','expanded','difference']].mean()
            allrows.append(dict(region=region,quintile=band,block_pairs=len(vals),min_n=groups.size().min(),
                mean_g_difference=vals.g_diff.mean(),mean_radius=vals.radius.mean(),
                mean_difference=vals.difference.mean(),mean_ratio=(vals.expanded/vals.control).mean(),
                lower=vals.difference.min(),upper=vals.difference.max(),negative=(vals.difference<0).sum()))
    save(out,'fiber_geometry',allrows)

def exhaustive():
    # Compare the assignment program with all one-to-one admissible subsets.
    rng=np.random.default_rng(8213)
    for n,m in [(3,4),(4,3),(4,4),(4,6)]:
        for j in range(12):
            def synth(t):
                f=pd.DataFrame(dict(area=1+rng.integers(0,4,t)*.06,g=rng.uniform(.5,.9,t)))
                f["relative"]=1/f.g-1
                f["sheath"]=np.sqrt(f.area/np.pi)*f.relative
                return f
            x,y=synth(n),synth(m)
            delta=np.abs(np.log(x.area.to_numpy()[:,None]/y.area.to_numpy()))
            gap=y.g.to_numpy()[None,:]-x.g.to_numpy()[:,None]
            if delta.min()>np.log(1.1):continue
            r=worst(x,y,1.1)
            for k in range(min(n,m),0,-1):
                gaps=[gap[i,h].mean() for i in combinations(range(n),k)
                      for h in permutations(range(m),k) if np.max(delta[i,h])<=np.log(1.1)]
                if gaps:break
            assert r['n']==k and np.allclose([min(gaps),max(gaps)],[r['least'],r['greatest']])
    print('Assignment bounds agree with exhaustive subset tests.')

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    exhaustive()
    geometry(*sys.argv[1:])
