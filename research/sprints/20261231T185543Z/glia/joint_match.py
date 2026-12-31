"""Matched comparisons. No effect variable in any distance."""
from pathlib import Path
import sys,itertools
import numpy as np
import pandas as pd
from joint import scores,donor,ARMS
from joint_space import tables,TARGETS,PAIR,SETS
from ipsc_load import load
from nuclei import save

def scale(d):
    return pd.DataFrame(dict(span=np.log2(d.gene),exon=np.log2(d.exon),
        a=d.first_avg,b=d.second_avg,neural=d.pseudobulk,cell=d.per_cell,
        neuron=np.log2(d.neuron+.5),glia=np.log2(d.glia+.5)),index=d.index)
def select(d,t,i,rule,limit=50):
    cols=['span','exon','a','b']
    eligible=(d.main & ~d.key.isin(TARGETS)).to_numpy()
    if rule!='size_rna':
        eligible &= d.atlas_reliable.to_numpy()
        if rule=='both_levels':cols+=['neuron','glia']
        else:cols+=['cell' if rule=='cell' else 'neural']
    if rule=='long' and t.span.iloc[i]>=np.log2(500000):eligible &= (d.gene>=500000).to_numpy()
    if rule=='high':eligible &= d.strong.to_numpy()
    if rule=='x':eligible &= d.chrom_1.eq('X').to_numpy()
    a=t[cols].to_numpy()
    dist=np.sqrt(((a-a[i])**2).sum(1))
    ids=np.argsort(np.where(eligible,dist,np.inf),kind='stable')[:limit]
    assert np.isfinite(dist[ids]).all() and eligible[ids].all() and i not in ids
    return ids,dist[ids]
def target(d,key):
    i,=np.flatnonzero(d.key.eq(key))
    return i
def summarize(d,cache):
    with np.load(Path(cache)/'joint_values.npz',allow_pickle=False) as z:
        ar=z['ar'];st=z['st'];a=z['a'];b=z['b']
    assert ar.shape==(len(d),4,5)
    signal=ar[:,:,0].min(1)
    score=st[:,:,0].min(1)
    robust=ar[:,:,1].min(1)
    return ar,st,signal,score,robust,a,b
def main(cache,out):
    d,x,y,ii=tables(cache)
    t=scale(d)
    ar,st,signal,score,robust,a,b=summarize(d,cache)
    primary=d.main.to_numpy()
    obs=[];cov=[];paired=[];pairs=[]
    for rule in ['size_rna','spinal','cell','long','both_levels','high','x']:
        matched={}
        for name in TARGETS:
            if rule=='x' and name not in ('MID1','AR'):continue
            i=target(d,name)
            neighbors,dist=select(d,t,i,rule)
            matched[name]=neighbors[:25]
            for k in (10,25,50):
                g=neighbors[:k]
                q=ar[g,:,0]
                margins=ar[i,:,0]-np.median(q,axis=0)
                obs.append(dict(rule=rule,key=name,n=k,target_pass=bool(d.iloc[i].main),
                  query_minimum=2**signal[i],global_at_least=(primary&(signal>=signal[i])).sum(),
                  neighbor_at_least=(signal[g]>=signal[i]).sum(),neighbor_median=2**np.median(signal[g]),
                  neighbor_mean_arms_at_least=(score[g]>=score[i]).sum(),
                  neighbor_omit_at_least=(robust[g]>=robust[i]).sum(),distance_min=dist[0],distance_max=dist[k-1],
                  query_bp=d.gene.iloc[i],median_bp=d.gene.iloc[g].median(),
                  median_abs_span_difference=np.median(np.abs(t.span.iloc[g]-t.span.iloc[i])),
                  median_abs_neural_difference=np.nanmedian(np.abs(t.neural.iloc[g]-t.neural.iloc[i])),
                  **{key+'_relative':2**v for key,v in zip(ARMS,margins)}))
                if k==25 and rule=='spinal':
                    for rank,j in enumerate(g,1):
                        cov.append(dict(gene=name,rank=rank,matched=d.key.iloc[j],distance=dist[rank-1],
                             bp=d.gene.iloc[j],exon=d.exon.iloc[j],first_avg=d.first_avg.iloc[j],
                             second_avg=d.second_avg.iloc[j],neural=d.pseudobulk.iloc[j],
                             minimum=2**signal[j],**{key:2**v for key,v in zip(ARMS,ar[j,:,0])}))
        if rule=='x':continue
        indices=np.array([target(d,name) for name in PAIR])
        def panel(k):return ar[k,:,0].mean(0)
        assumed=panel(indices)
        def reduced(z):
            # Shared reference correction within every sample, then donor-level comparison.
            return np.stack([z[i]-np.median(z[matched[d.key.iloc[i]]],axis=0) for i in indices]).mean(0)[None,:]
        m,_=scores(donor(reduced(a),reduced(b)))
        mixed=sorted(set(tuple(sorted((i,j))) for i in matched[PAIR[0]] for j in matched[PAIR[1]] if i!=j))
        yy=np.stack([panel([i,j]) for i,j in mixed])
        paired.append(dict(rule=rule,n=len(mixed),shared_neighbors=len(set(matched[PAIR[0]])&set(matched[PAIR[1]])),
          observed=2**assumed.min(),matched_as_high=(yy.min(1)>=assumed.min()).sum(),
          matched_median=2**np.median(yy.min(1)),matched_p95=2**np.quantile(yy.min(1),.95),
          matched_nonnegative=(yy.min(1)>0).sum(),**{k+'_relative':2**v for k,v in zip(ARMS,m[0,:,0])},
          omit_single_min=2**m[0,:,1].min(),omit_both_min=2**m[0,:,3].min()))
    for g,h in itertools.combinations(sorted(SETS['six']),2):
        ids=[target(d,n) for n in (g,h)]
        avg=lambda z:z[ids].mean(0)[None,:]
        m,_=scores(donor(avg(a),avg(b)))
        pairs.append(dict(gene1=g,gene2=h,**{k:2**v for k,v in zip(ARMS,m[0,:,0])},
             minimum=2**m[0,:,0].min(),omit_single_min=2**m[0,:,1].min(),omit_both_min=2**m[0,:,3].min()))
    save(out,'joint_matched',obs)
    save(out,'joint_neighbors',cov)
    save(out,'joint_pairs',paired)
    save(out,'joint_all_pairs',pairs)
    base,u,s,tx=load(cache)
    j=target(d,'MID1')
    extra=[]
    ext=(base.Exons>0)&(base['Gene length']>base['Exon length'])
    # Same class definitions as in ipsc_counts, using +1 read before log transforms.
    for assay in ['te','tj','ti','ue','uj','ui','intrinsic','intrinsic_unique']:
        if assay.startswith('intrinsic'):
            ti,te=('ti','te') if assay=='intrinsic' else ('ui','ue')
            denom=u[ti][ext].sum(0)/u[te][ext].sum(0)
            v=np.log2((u[ti][ii]+1)/(u[te][ii]+1)/denom)
        else:
            denom=u[assay][ext].sum(0) if assay[-1]=='i' else u[assay].sum(0)
            v=np.log2((u[assay][ii]+1)/denom*1.e6)
        z,_=scores(donor(v,b))
        m=z[:,:2,0].mean(1)
        eligible=d.strong.to_numpy()&(d.gene>d.exon).to_numpy()
        for which in ['size_rna','spinal','high','x']:
            k,_=select(d,t,j,which,25)
            extra.append(dict(method=assay,rule=which,ratio=2**m[j],
                           eligible=eligible.sum(),global_at_least=(eligible&(m>=m[j])).sum(),
                           n=len(k),neighbors_at_least=(m[k]>=m[j]).sum(),
                           neighbor_median=2**np.median(m[k]),neighbor_p95=2**np.quantile(m[k],.95)))
    save(out,'joint_first_mid1',extra)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    main(*sys.argv[1:])
