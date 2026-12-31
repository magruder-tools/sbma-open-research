"""Enumerate 10 x 35 reallocations. Groups of paired measurements move together.
Counts are descriptive and the pair of interest was selected after inspection.
"""
from pathlib import Path
import sys,itertools
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from joint import scores,donor,data_versions,ARMS
from joint_space import tables,TARGETS,PAIR,SETS
from joint_match import scale,target
from nuclei import save

def reorder(first,n):
    options=list(itertools.combinations(range(first.shape[2]),n))
    labels=np.array([np.isin(np.arange(first.shape[2]),ix) for ix in options])
    assert np.array_equal(labels[0],np.arange(first.shape[2])<n)
    w=labels/n-(1-labels)/(first.shape[2]-n)
    return np.einsum('gck,sk->sgc',first,w)

def count(z,threshold=0.):
    return (z>threshold).sum(axis=-1)

def joint(aa,bb):
    return np.minimum(aa.min(2)[:,None,:],bb.min(2)[None,:,:])

def rank(v,l):
    x=np.array(v).flatten()
    original=x[0]
    return dict(statistic=l,observed=original,tail_high=(x>=original-1e-9).sum(),
                tail_low=(x<=original+1.e-9).sum(),assignments=len(x),q05=np.quantile(x,.05),
                q50=np.median(x),q95=np.quantile(x,.95),minimum=x.min(),maximum=x.max())

def categories(d):
    primary=d.main
    neuronal=d.atlas_reliable&(d.pseudobulk>=1)
    long=d.gene>=500000
    return dict(main=primary,high=d.strong,long=primary&long,
          higher_long=d.strong&long,neuronal=primary&neuronal,long_neural=primary&long&neuronal,
          other_long=primary&long&d.atlas_reliable&~neuronal,
          mega=primary&(d.gene>=1000000),mega_neural=primary&(d.gene>=1000000)&neuronal,
          mega_no_targets=primary&(d.gene>=1000000)&~d.key.isin(TARGETS))

def thresholds(u,v):
    high=joint(u,v)
    low=joint(-u,-v)
    at=count(high);below=count(low)
    yield rank(at,'all_higher')
    yield rank(below,'all_lower')
    yield rank(at-below,'signed_count')
    yield rank(np.abs(at-below),'absolute_balance')
    yield rank(count(high,np.log2(1.4)),'at_least_1_4')
    yield rank(high.max(2),'best_any')
    yield rank(np.median(high,axis=2),'median_minimum')
    yield rank(np.minimum(u.mean(2).mean(1)[:,None],v.mean(2).mean(1)[None,:]),'smaller_avg')
    for name,t in [('first',u),('second',v)]:
        yield rank(t.mean((1,2)),name+'_mean')
        yield rank(np.median(t.mean(2),axis=1),name+'_median')
    
def pair_comparison(d,u,v,version):
    q=np.array([target(d,k) for k in PAIR])
    x=joint(u[:,q].mean(1,keepdims=True),v[:,q].mean(1,keepdims=True))[:,:,0]
    six=np.array([target(d,k) for k in SETS['six']])
    rows=[]
    for group,ix in [('six',six)]+[(k,np.flatnonzero(z)) for k,z in categories(d).items() if k in (
         'long_neural','mega','mega_neural','long')]:
        # Each possible gene pair is evaluated, with all donor reallocations.
        ii,jj=np.triu_indices(len(ix),1)
        total=np.zeros((10,35),int)
        best=np.full((10,35),-100.)
        same=np.zeros_like(total)
        for start in range(0,len(ii),500):
            a=ix[ii[start:start+500]];b=ix[jj[start:start+500]]
            ab=joint((u[:,a]+u[:,b])/2,(v[:,a]+v[:,b])/2)
            total+=(ab>=x[0,0]-1.e-9).sum(2)
            same+=(ab>=x[:,:,None]-1.e-9).sum(2)
            best=np.maximum(best,ab.max(2))
        assert total[0,0]==same[0,0]
        rows.append(dict(version=version,group=group,n_genes=len(ix),n_pairs=len(ii),target_ratio=2**x[0,0],
          actual_at_least=total[0,0],max_ratio=2**best[0,0],
          allocations_any_as_high=(total>0).sum(),allocations_best_as_high=(best>=best[0,0]-1.e-9).sum(),
          allocations_count_as_high=(total>=total[0,0]).sum(),median_pairs_as_high=np.median(total),
          allocations_fixed_pair_as_high=(x>=x[0,0]-1.e-9).sum(),n_allocations=x.size))
    return rows

def run(cache,out):
    obs=[];pair=[]
    for version,d,a,b in data_versions(cache):
        if version not in ['primary','unadjusted','te','tj','ti','tx']:continue
        f,g=donor(a,b)
        u=reorder(f,3)
        v=reorder(g,4)
        assert u.shape==(10,len(d),2) and v.shape==(35,len(d),2)
        est,_=scores((f,g))
        assert np.allclose(np.c_[u[0],v[0]],est[:,:,0])
        for category,keep in categories(d).items():
            for r in thresholds(u[:,keep],v[:,keep]):
                obs.append(dict(version=version,context=category,n=keep.sum(),**r))
        pair.extend(pair_comparison(d,u,v,version))
        print(version,flush=True)
    save(out,'joint_relabel',obs)
    save(out,'joint_pair_search',pair)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    run(*sys.argv[1:])
