"""How sensitive is the observed mean g-ratio gap to the choice of matched fibers?
Extrema over maximum-cardinality matchings and a hypothetical relative scale check.
"""
from itertools import product
import sys
import numpy as np
from scipy.optimize import linear_sum_assignment
import pandas as pd
from nuclei import save
from myelin import read,pair

def worst(x,y,cap,rel=1.):
    diff=y.g.to_numpy()[None,:]-x.g.to_numpy()[:,None]
    delta=np.abs(np.log(x.area.to_numpy()[:,None]/(y.area.to_numpy()[None,:]*rel)))
    ok=delta<=np.log(cap)
    output=[]
    for idx,cost in enumerate([delta,diff,-diff]):
        # Allowed differences are between -1 and +1 and allowed log distances are below one.
        # A penalty greater than twice the maximum number of pairs forces highest cardinality.
        penalty=1+max(cost.shape)*np.log(cap) if idx==0 else 1+2*min(cost.shape)
        i,j=linear_sum_assignment(np.where(ok,cost,penalty))
        w=ok[i,j]
        assert w.sum()>0
        output.append((w.sum(),diff[i[w],j[w]].mean()))
    (n,observed),(lo,least),(hi,greatest)=output
    assert lo==hi==n and least-1e-12<=observed<=greatest+1e-12
    if rel==1:
        a=pair(x,y,cap)
        assert n==a['pairs'] and abs(observed-a['difference'])<1.e-9,(n,a['pairs'],observed,a['difference'])
    return dict(n=n,difference=observed,least=least,greatest=greatest)

def test(folder,out):
    d=read(folder,out)
    values=[];summary=[];stats=[]
    for region,v in d.groupby('region'):
        arms=[v[v.arm==lab].groupby('name') for lab in ['WT','97Q']]
        for cap in [1.05,1.1,1.25]:
            for factor in ([.6,.75,.9,1.,1.1,1.25,1.5,2] if cap==1.1 else [1.]):
                z=[]
                for (left,x),(right,y) in product(*arms):
                    r=dict(region=region,cap=cap,relative=factor,wt=left,q=right,**worst(x,y,cap,factor))
                    z.append(r)
                    if factor==1:values.append(r)
                tab=pd.DataFrame(z)
                summary.append(dict(region=region,cap=cap,relative=factor,average=tab.difference.mean(),
                    lowest_average=tab.least.mean(),highest_average=tab.greatest.mean(),
                    worst_pair=tab.least.min(),mean_positive=(tab.difference>0).sum(),
                    necessarily_positive=(tab.least>0).sum(),min_n=tab.n.min(),max_n=tab.n.max()))
        # Compare both arms with the same inner-area distribution and equal weight per block.
        groups=pd.qcut(v.area,5,labels=False)
        g=v.assign(band=groups).groupby(['arm','name','band']).g.agg(['size','mean']).reset_index()
        assert len(g)==30 and g['size'].min()>=1
        for band,part in g.groupby('band'):
            wt=part[part.arm=='WT']['mean'].to_numpy()
            ar=part[part.arm=='97Q']['mean'].to_numpy()
            D=ar[:,None]-wt[None,:]
            stats.append(dict(region=region,quintile=band+1,smallest_block=part['size'].min(),
                control=wt.mean(),expanded=ar.mean(),gap=D.mean(),minimum=D.min(),maximum=D.max(),
                n_positive=(D>0).sum()))
    save(out,'fiber_bounds',values)
    save(out,'fiber_stress',summary)
    save(out,'fiber_standardized',stats)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    test(*sys.argv[1:])
