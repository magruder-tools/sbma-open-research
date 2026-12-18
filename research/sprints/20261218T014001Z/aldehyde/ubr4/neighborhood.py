"""P57k.3. Compare a fixed SOD1 spatial ranking against held-out data.
Each gene is matched on average abundance in SOD1 and in the pooled test set.
The input Y has log2 expression levels, one column per biological replicate.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from itertools import combinations
from scipy.stats import spearmanr
from audit import FIG6
from spatial_input import reader
from spatial import PANEL


def design(folder,sections,out):
    total={}
    for name,genes,a,y in reader(folder):
        if not name.startswith('SOD'):continue
        expr=pd.Series(np.asarray(a.sum(axis=1)).ravel(),index=genes)
        total[name]=expr[~expr.index.duplicated(False)]/float(a.sum())*1e6
    mean=pd.DataFrame(total).mean(axis=1)
    ranks={}
    for k in ['local','naive']:
        d=pd.read_csv(sections/(k+'.csv'),index_col=0)
        assert d.shape==(4476,6)
        d=d.sort_values('mean',ascending=False)
        d['side']=0
        n=int(np.ceil(len(d)*.05))
        d.iloc[:n,-1]=1
        d.iloc[-n:,-1]=-1
        d=d.drop(PANEL+FIG6,errors='ignore')
        d['spatial']=mean.loc[d.index]
        assert d.spatial.min()>0
        ranks[k]=d[['mean','side','spatial']]
        ranks[k].to_csv(out/(k+'_set.csv'),float_format='%.9g')
        print(k,d.side.value_counts().to_dict())
    return ranks


def choose(n,nt):
    return np.array(list(combinations(range(n),nt)))


def evaluate(z,mask,paired=False,unlinked=False):
    # Conditional permutation over subjects. Two-sided relative to zero.
    observed=z[mask].mean()-z[~mask].mean()
    if paired:
        from itertools import product
        change=z[mask]-z[~mask]
        assert len(change)<=16
        null=np.array(list(product([-1,1],repeat=len(change)))) @ change / len(change)
        drop=(change.sum()-change)/(len(change)-1)
        return [observed,np.mean(abs(null)>=abs(observed)-1e-10),len(null),min(drop),max(drop)]
    if unlinked:return [observed,np.nan,0,np.nan,np.nan]
    n=len(z)
    m=int(mask.sum())
    take=choose(n,m)
    val=z[take].sum(axis=1)
    null=val/m-(sum(z)-val)/(n-m)
    p=np.mean(abs(null)>=abs(observed)-1e-10)
    drop=np.array([z[mask&(np.arange(n)!=i)].mean()-z[(~mask)&(np.arange(n)!=i)].mean()for i in range(n)])
    return [observed,p,len(null),min(drop),max(drop)]


def score(y,rank,bins=8):
    # Symmetric pooled abundance preserves exchangeability of labels.
    assert y.index.is_unique
    q=rank.loc[rank.index.intersection(y.index)].sort_index().copy()
    y=y.loc[q.index]
    q['pool']=y.mean(axis=1)
    q['stratum']=0
    if bins>1:
        q['stratum']=bins*pd.qcut(q.spatial.rank(method='first'),bins,labels=False)+pd.qcut(q.pool.rank(method='first'),bins,labels=False)
    mid=q.side==0
    means=y[mid].groupby(q.stratum[mid]).mean()
    q=q[q.stratum.isin(means.index)]
    residual=y.loc[q.index].values-means.loc[q.stratum].values
    # Both tails compare against the remaining middle genes in the same bins.
    high=residual[q.side==1].mean(axis=0)
    low=residual[q.side==-1].mean(axis=0)
    return q,high,low


def compare(name,y,case,ranks,bins=(8,1,5),paired=False,unlinked=False,**metadata):
    result=[]
    mask=np.asarray(case,bool)
    assert mask.shape==(len(y.columns),) and min(mask.sum(),(~mask).sum())>1
    assert np.isfinite(y.to_numpy()).all()
    for k,s in ranks.items():
        for n in bins:
            q,h,l=score(y,s,n)
            x=y.loc[q.index].to_numpy()
            d=x[:,mask].mean(axis=1)-x[:,~mask].mean(axis=1)
            common=dict(contrast=name,ranking=k,bins=n,n_case=mask.sum(),n_control=(~mask).sum(),genes=len(q),
                        high_n=sum(q.side==1),low_n=sum(q.side==-1),
                        rho=spearmanr(d,q['mean']).statistic,**metadata)
            for label,value in [('high',h),('low',l),('difference',h-l)]:
                fields=['effect','p','n_assignments','omit_min','omit_max']
                result.append(dict(common,side=label,paired=paired,unlinked=unlinked,**dict(zip(fields,evaluate(value,mask,paired,unlinked)))))
    return result


def summary(results,out,filename):
    x=pd.DataFrame(results)
    x.to_csv(out/filename,index=False,float_format='%.9g')
    view=x[(x.ranking=='local')&(x.bins==8)]
    print(view[view.side=='high'][['contrast','high_n','low_n','rho','effect','p','omit_min','omit_max']].round(4).to_string(index=False))
    print(view.pivot(index='contrast',columns='side',values='effect').round(4).to_string())
