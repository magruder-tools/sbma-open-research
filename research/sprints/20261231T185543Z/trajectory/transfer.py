"""Carry fixed printed signs into the two older human RNA datasets.
First generate the common human annotation and caches with the glia scripts.
"""
import sys,itertools
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from source import save
from estimates import tables,HST
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'glia'))
from joint import data_versions,donor,scores,ARMS
from joint_labels import reorder

def lists(t):
    def cut(name):
        d=t[name]
        return d[d.valid].set_index('id')
    b=cut('d28T')
    a=cut('d21')
    k=b.index.intersection(a.index)
    assert len(k)==209 and (a.loc[k,'beta']*b.loc[k,'beta']>0).all()
    ok=k[(b.loc[k,'padj']<.05)&(a.loc[k,'padj']<.05)]
    return dict(both=b.loc[k],both_adjusted=b.loc[ok],d28_only=b.drop(k),d21_only=a.drop(k),d28_all=b,d21_all=a,
                **{x:cut(x) for x in HST[:3]})

def lift(d,ref,level):
    ids=ref.index.intersection(d.index)
    if level in ['primary','strict','high']:
        ids=ids[d.loc[ids,'main'].to_numpy()]
    if level=='high':
        ids=ids[d.loc[ids,'strong'].to_numpy()]
    if level=='strict':
        ids=ids[ref.loc[ids,'symbol'].eq(d.loc[ids,'key']).to_numpy()]
    if level=='reliable_atlas':
        ids=ids[(d.loc[ids,'atlas_reliable']&d.loc[ids,'main']).to_numpy()]
    return d.index.get_indexer(ids),ref.loc[ids]

def weights(ref):
    up=(ref.beta>0).to_numpy(dtype=int)
    dn=(ref.beta<0).to_numpy(dtype=int)
    assert min(up.sum(),dn.sum())>0
    w=up/up.sum()-dn/dn.sum()
    assert abs(w.sum())<1.e-10
    return w

def gene_records(ref,idx,mat):
    # Correlations are across genes, not across clinical observations.
    u,v=scores(mat)
    effects=np.c_[u[:,:,0],v[:,:,0]]
    signs=np.sign(ref.beta.to_numpy())
    assert (signs!=0).all()
    for i,name in enumerate(ARMS+['first','second']):
        t=effects[:,i]
        yield dict(arm=name,total=len(idx),file_positive=(signs>0).sum(),file_negative=(signs<0).sum(),
              positive=t[signs>0].mean(),negative=t[signs<0].mean(),
              difference=t[signs>0].mean()-t[signs<0].mean(),
              median_difference=np.median(t[signs>0])-np.median(t[signs<0]),
              same=(t*signs>0).sum(),opposite=(t*signs<0).sum(),rho=spearmanr(t,ref.beta).statistic,
              same_all_arms=((effects[:,:4]*signs[:,None]>0).all(1)).sum(),
              opposite_all_arms=((effects[:,:4]*signs[:,None]<0).all(1)).sum())

def scores_by_group(v,w):
    # One signature per sample. No weighting by precision or effect size.
    return np.einsum('g,gcd->cd',w,v)

def alloc(s,n):
    x=reorder(s[None,:,:],n)[:,0]
    y=x.mean(1)
    i=y[0]
    omission=[]
    for j in range(s.shape[1]):
        a=[z for z in range(n) if z!=j]
        b=[z for z in range(n,s.shape[1]) if z!=j]
        omission.append(s[:,a].mean(1)-s[:,b].mean(1))
    omission=np.array(omission)
    z=omission.mean(1)
    info=dict(arm_1=x[0,0],arm_2=x[0,1],average=i,omit_min=z.min(),omit_max=z.max(),
              omit_arm_min=omission.min(),omit_arm_max=omission.max(),
              upper=(y>=i-1.e-9).sum(),lower=(y<=i+1.e-9).sum(),absolute=(abs(y)>=abs(i)-1.e-9).sum(),
              allocations=len(y))
    return y,x,info

def joint_check(y,z,a,b):
    # A sign-agnostic shared score. Negative value means different directions.
    def bidir(x,y):return np.maximum(np.minimum(x,y),np.minimum(-x,-y))
    both=bidir(y[:,None],z[None,:])
    high=np.minimum(a.min(1)[:,None],b.min(1)[None,:])
    low=np.minimum(-a.max(1)[:,None],-b.max(1)[None,:])
    four=np.maximum(high,low)
    return dict(two_study_score=both[0,0],two_study_tail=(both>=both[0,0]-1.e-9).sum(),
                printed_high=high[0,0],printed_low=low[0,0],four_arm_score=four[0,0],
                four_arm_tail=(four>=four[0,0]-1.e-9).sum(),joint_allocations=both.size)

def run(folder,cache,out):
    data=lists(tables(folder))
    check=[];des=[];arm=[];gr=[];joint=[];scoreset=[]
    for version,d,a,b in data_versions(cache):
        if version not in ('primary','te','tj','ti','tx','offset_0.1','offset_1','unadjusted'):continue
        for label,r in data.items():
            if version!='primary' and label not in ('both','d28_only'):continue
            for level in ['shared','primary','high','strict','reliable_atlas'] if version=='primary' else ['primary']:
                ix,ref=lift(d,r,level)
                pos=(ref.beta>0).sum();neg=(ref.beta<0).sum()
                key=dict(version=version,source=label,coverage=level)
                if version=='primary':
                    check.append(dict(**key,n_file=len(r),retained=len(ref),positive=pos,negative=neg,
                          symbol_agrees=ref.symbol.eq(d.iloc[ix].key).sum()))
                if min(pos,neg)<2:continue
                w=weights(ref)
                if version=='primary':
                    u=d.iloc[ix]
                    for direction,sub in [('positive',u[w>0]),('negative',u[w<0])]:
                        des.append(dict(source=label,coverage=level,direction=direction,n=len(sub),
                            span_median=sub.gene.median(),long=sub.gene.ge(500000).sum(),median_a=sub['first'].median(),
                            median_b=sub['second'].median(),median_atlas=sub.pseudobulk.median(),
                            atlas_reliable=sub.atlas_reliable.sum()))
                for mode in ['equal','full','first','last'] if version=='primary' else ['equal']:
                    f=donor(a[ix],b[ix],mode)
                    pair=[scores_by_group(s,w) for s in f]
                    rows=[alloc(v,n) for v,n in zip(pair,[3,4])]
                    if mode=='equal':
                        g=list(gene_records(ref,ix,f))
                        assert np.allclose([x['difference'] for x in g[-2:]],[x[2]['average'] for x in rows])
                        arm.extend([dict(**key,**row) for row in g])
                        joint.append(dict(**key,**joint_check(rows[0][0],rows[1][0],rows[0][1],rows[1][1])))
                    for study,(_,_,row) in zip(['first','second'],rows):
                        if mode=='full':
                            # Repeated related controls would violate exchangeability.
                            for name in ('upper','lower','absolute','allocations','omit_min','omit_max','omit_arm_min','omit_arm_max'):
                                row[name]=np.nan
                        gr.append(dict(**key,mode=mode,study=study,genes=len(ix),**row))
                if level=='primary' and label=='both' and version=='primary':
                    u,v=scores(donor(a[ix],b[ix]))
                    for i,(ident,p) in enumerate(ref.iterrows()):
                        scoreset.append(dict(ensembl=ident,symbol=d.loc[ident,'key'],in_file=p.symbol,
                               sign='positive' if w[i]>0 else 'negative',**dict(zip(ARMS,u[i,:,0])),
                               first=v[i,0,0],second=v[i,1,0]))
    for name,rows in [('coverage',check),('features',des),('arms',arm),('groups',gr),('joint',joint),('genes',scoreset)]:
        save(out,'transfer_'+name,rows)

if __name__=='__main__':
    run(*sys.argv[1:])
