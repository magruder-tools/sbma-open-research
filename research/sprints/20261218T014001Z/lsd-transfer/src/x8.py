"""Mouse muscle reference transfer test."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import itertools as it
import sys

def norm(x,mode='ratio',off=.5):
    v=x.values.astype(float)
    if mode=='ratio':
        t=np.log(v[(v>0).all(1)])
        s=np.exp(np.median(t-t.mean(1)[:,None],axis=0))
    elif mode=='total':
        s=v.sum(0)/np.exp(np.log(v.sum(0)).mean())
    else: raise ValueError
    return pd.DataFrame(np.log2(v/s+off),index=x.index,columns=x.columns)

def pair(x,y,mode='ratio',off=.5):
    c=pd.concat([x,y],axis=1,join='inner')
    v=norm(c,mode,off)
    return v,v.iloc[:,x.shape[1]:].mean(1)-v.iloc[:,:x.shape[1]].mean(1),c.mean(1)

def log_panel(a,left,right):
    return a.loc[left].mean(0)-a.loc[right].mean(0)

def exact(scores,n):
    x=np.asarray(scores)
    split=np.array(list(it.combinations(range(len(x)),n)))
    sums=x[split].sum(1)
    diffs=(x.sum()-sums)/(len(x)-n)-sums/n
    delta=diffs[0]
    return dict(n_reference=n,n_comparison=len(x)-n,
           mean_log2_difference=delta,fold_balance=2**delta,
           min_delta=diffs.min(),max_delta=diffs.max(),
           positive_assignments=(diffs>=delta-1e-11).sum(),
           either_assignments=(abs(diffs)>=abs(delta)-1e-11).sum(),
           assignments=len(diffs),complete_order=bool(x[:n].max()<x[n:].min() or x[n:].max()<x[:n].min()))

def universe(ms,ann,folder,k=3,mode='ratio',off=.5):
    score=pd.read_csv(folder/f'fit{k}.tsv',index_col=0,sep='\t',keep_default_na=False,na_values=[''])
    ko=pd.read_csv(folder/'GSE230546_S22186_read_counts.txt.gz',index_col=0,sep='\t',na_filter=False)
    ko=ko[~ko.index.duplicated(keep=False)]
    symbols=ann.loc[ann.symbol.notna()&(~ann.symbol.duplicated(keep=False))].symbol
    assert symbols.is_unique and ko.index.is_unique and score.index.is_unique
    tr,td,avg=pair(ms['D'],ms['T'],mode,off)
    st,sd,_=pair(ms['midWT'],ms['midMut'],mode,off)
    u=pd.DataFrame({'symbol':symbols,'treatment':td,'mean_tissue':avg,'stage':sd})
    u['mean_control']=u.symbol.map(ko.mean(1))
    u['KO']=u.symbol.map(score.log2FoldChange)
    u['stat']=u.symbol.map(score.stat)
    u['padj']=u.symbol.map(score.padj)
    u['biotype']=ann.biotype
    u=u[(u.symbol!='Kdm1a')&(u.mean_tissue>=25)&(u.mean_control>=25)].dropna(subset=['stage','KO','stat','treatment'])
    return u,tr,st

def select(u,n=100,threshold=np.log2(1.3)):
    h=u[u.stage.abs()<threshold]
    up=h[h.stat>0].nlargest(n,'stat').index
    dn=h[h.stat<0].nsmallest(n,'stat').index
    assert len(up)==len(dn)==n
    return up,dn
