"""Robustness to paired subdivisions, donor definition and single omissions.
Each expression matrix has genes as rows and paired human cultures as columns.
"""
from pathlib import Path
import sys,itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from joint_space import tables,TARGETS,PAIR,SETS
from ipsc_load import load
from nuclei import save

ARMS=['DHT','vehicle','NT','P4']
def center(z,ok):
    v=z[ok]
    m=np.median(v-v.mean(1)[:,None],axis=0)
    return z-m

def data_versions(cache):
    d,x,y,ii=tables(cache)
    base,u,s,_=load(cache)
    assert d.index.equals(base.index[ii])
    ok=d.main.to_numpy()
    assert ok.sum()==12032
    a=np.log2(x+.5)
    b=np.log2(y+1)
    a0=center(a,ok)
    b0=center(b,ok)
    yield 'primary',d,a0,b0
    yield 'unadjusted',d,a,b
    for floor in (.1,1):
        yield 'offset_'+str(floor),d,center(np.log2(x+floor),ok),b0
    for key in ['te','tj','ue','uj','ti']:
        z=u[key][ii].astype(float)
        # Positive offset of one read, then robust library size correction.
        yield key,d,center(np.log2(z+1),ok),b0
    tx=s.reindex(d.index).fillna(0).to_numpy()
    assert (tx[d.key.isin(TARGETS)].sum(1)>0).all()
    yield 'tx',d,center(np.log2(tx+.5),ok),b0

def donor(a,b,mode='equal'):
    first=a.reshape(len(a),6,2).transpose(0,2,1)
    second=b.reshape(len(b),2,8)
    def adj(v,n):
        if mode=='full':return v
        if mode=='first':return v[:,:,:-1]
        if mode=='last':return np.concatenate([v[:,:,:-2],v[:,:,-1:]],axis=2)
        assert mode=='equal'
        return np.concatenate([v[:,:,:-2],v[:,:,-2:].mean(2,keepdims=True)],axis=2)
    return adj(first,3),adj(second,4)

def within(a,b):
    # Columns are individual donor groups after aggregating related labels.
    m=a.mean(-1);n=b.mean(-1)
    x=(a.sum(-1,keepdims=True)-a)/(a.shape[-1]-1)
    y=(b.sum(-1,keepdims=True)-b)/(b.shape[-1]-1)
    lo=np.minimum(x.min(-1)-n,m-y.max(-1))
    hi=np.maximum(x.max(-1)-n,m-y.min(-1))
    return np.stack([m-n,lo,hi,x.min(-1)-y.max(-1),x.max(-1)-y.min(-1)],axis=-1)

def scores(donors):
    terms=[];study=[]
    for v,n in zip(donors,[3,4]):
        t=v.mean(1)
        terms.append(within(v[:,:,:n],v[:,:,n:]))
        study.append(within(t[:,:n],t[:,n:]))
    arms=np.concatenate(terms,axis=1)
    study=np.stack(study,axis=1)
    assert np.allclose(arms[:,:2,0].mean(1),study[:,0,0])
    assert np.allclose(arms[:,2:,0].mean(1),study[:,1,0])
    return arms,study

def names(d):
    a=list(TARGETS)
    return a+['pair','six'],[np.flatnonzero(d.key.isin([key])) for key in a]+[
        np.flatnonzero(d.key.isin(panel)) for panel in [PAIR,SETS['six']]]

def describe(key,row):
    return dict(key=key,**{tag:2**v for tag,v in zip(ARMS,row[:,0])},minimum=2**row[:,0].min(),
        first=2**row[:2,0].mean(),second=2**row[2:,0].mean(),
        minimum_omit_one=2**row[:,1].min(),minimum_omit_both=2**row[:,3].min())
    
def run(cache,out):
    tests=[];detail=[];overview=[];lists=[]
    for version,d,a,b in data_versions(cache):
        queries,members=names(d)
        assert [len(x) for x in members]==[1]*8+[2,6]
        av=lambda v:np.stack([v[i].mean(0) for i in members])
        for mode in (['equal','full','first','last'] if version in ('primary','te','tj') else ['equal']):
            x,s=scores(donor(av(a),av(b),mode))
            for i,name in enumerate(queries):
                tests.append(dict(version=version,grouping=mode,**describe(name,x[i])))
                if version not in ('primary','te','tj','ti','tx') or mode!='equal':continue
                for label,row in zip(ARMS+['first_mean','second_mean'],np.concatenate([x[i],s[i]])):
                    detail.append(dict(key=name,version=version,arm=label,ratio=2**row[0],
                         omit_one_min=2**row[1],omit_one_max=2**row[2],
                         omit_both_min=2**row[3],omit_both_max=2**row[4]))
        ar,st=scores(donor(a,b))
        if version=='primary':
            np.savez_compressed(Path(cache)/'joint_values.npz',ar=ar,st=st,a=a,b=b)
        for part,ok in [('main',d.main),('higher',d.strong),('long',d.main&(d.gene>=500000)),
              ('short',d.main&(d.gene<50000)),('neuronal',d.main&d.atlas_reliable&(d.pseudobulk>=1)),
              ('long_neural',d.main&(d.gene>=500000)&d.atlas_reliable&(d.pseudobulk>=1))]:
            g=np.flatnonzero(ok)
            for sign in (1,-1):
                low=(sign*ar[:,:,0]).min(1)
                omit=(sign*ar[:,:,1 if sign==1 else 2]).min(1)
                joint=(sign*st[:,:,0]).min(1)
                passing=ok&(low>=np.log2(1.25))&(omit>0)
                overview.append(dict(version=version,context=part,sign=sign,n=len(g),
                   rho=spearmanr(st[g,0,0],st[g,1,0]).statistic,
                   first_center=2**np.median(st[g,0,0]),second_center=2**np.median(st[g,1,0]),
                   four_arms=(low[g]>0).sum(),four_at_least_125=(low[g]>=np.log2(1.25)).sum(),
                   four_at_least_14=(low[g]>=np.log2(1.4)).sum(),
                   four_omit_one=(omit[g]>0).sum(),both_average=(joint[g]>0).sum(),pass_n=passing.sum()))
                if version in ('primary','tj') and part=='main':
                    eligible=np.flatnonzero(passing)
                    top=eligible[np.argsort(-low[eligible],kind='stable')[:30]]
                    for rank,i in enumerate(top,1):
                        r=d.iloc[i]
                        lists.append(dict(version=version,sign=sign,rank=rank,gene_id=d.index[i],
                          key=r.key,span=r.gene,first_median=r['first'],second_median=r['second'],
                          minimum_consistent_factor=2**low[i],minimum_omission_factor=2**omit[i],
                          **{arm:2**val for arm,val in zip(ARMS,ar[i,:,0])}))
    save(out,'joint_versions',tests)
    save(out,'joint_omissions',detail)
    save(out,'joint_background',overview)
    save(out,'joint_examples',lists)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    run(*sys.argv[1:])
