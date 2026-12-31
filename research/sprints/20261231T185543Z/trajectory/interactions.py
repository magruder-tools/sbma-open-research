"""Regional dependence and scale checks for GSE217297. Exploratory after the first read."""
import sys,itertools
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from pool import lists,read,by_name
from source import save

def comparisons(data):
    c,m,d,n=np.split(data.to_numpy(),4,axis=1)
    gross=(n.mean(1)-d.mean(1))-(m.mean(1)-c.mean(1))
    low=np.inf;high=-np.inf
    # Omit one per group with no assumption about the pairing between regions.
    def cut(x):
        return (x.sum(1,keepdims=True)-x)/2
    pp,qq,rr,ss=[cut(g) for g in [c,m,d,n]]
    low=ss.min(1)-rr.max(1)-qq.max(1)+pp.min(1)
    high=ss.max(1)-rr.min(1)-qq.min(1)+pp.max(1)
    matches=list(itertools.permutations(range(3)))
    contrast=[]
    for i,j in itertools.product(matches,repeat=2):
        delta=(n[:,i]-m)[:,:,None]-(d[:,j]-c)[:,None,:]
        assert np.allclose(delta.mean((1,2)),gross)
        contrast.append((delta<0).sum((1,2)))
    return gross,low,high,np.min(contrast,0),np.max(contrast,0)

def run(folder,source,out):
    data,_=read(folder)
    target=by_name(source)
    result=defaultdict(list)
    panels=lists(source)
    for method,a in data.items():
        for floor in [.001,.01,.1,.5,1]:
            z=np.log2(a+floor)
            cols=target.entrez_m[target.entrez_m.isin(z.index)]
            eff,lo,hi,q1,q2=comparisons(z.loc[cols])
            for i,label in enumerate(cols.index):
                result['regional_difference'].append(dict(metric=method,offset=floor,human=label,mouse=target.loc[label,'symbol_m'],
                       ratio_of_ratios=2**eff[i],omit_one_per_group_min=2**lo[i],omit_one_per_group_max=2**hi[i],
                       lumbar_lower_pairs_min=q1[i],lumbar_lower_pairs_max=q2[i],possible_pairs=9,pairing_scenarios=36))
            for j,region in enumerate(['Brachial','Lumbar']):
                d=panels[region]
                raw=a.loc[d.index].iloc[:,6*j:6*j+6]
                logged=np.log2(raw+floor)
                change=logged.iloc[:,3:].mean(1)-logged.iloc[:,:3].mean(1)
                for k in [0,.1,.5,1,5]:
                    mask=raw.median(1)>=k
                    r=change[mask];ref=d.loc[mask,'beta']
                    if len(r)<3:continue
                    result['regional_rank'].append(dict(region=region,scale=method,offset=floor,median_min=k,genes=len(r),
                       lower=(r<0).sum(),above_floor=(raw[mask].min(1)>floor).sum(),
                       median_absolute_error=(r-ref).abs().median(),rho=spearmanr(r,ref).statistic))
    for k,r in result.items():save(out,k,r)
if __name__=='__main__':
    run(*sys.argv[1:])
