"""A prospective check on a retrospectively selected cross-species panel.
Assumes the already stated orientation without using agreement to set it.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from source import save
from conservation import joined,sets
from transfer import lists,weights,alloc,joint_check,scores_by_group
from estimates import tables
from joint import data_versions,donor,scores,ARMS
from joint_labels import reorder
from joint_match import scale

def pick(folder):
    k=joined(folder,'mgi')
    data=k['d28T'].join(k['12m'],how='inner',lsuffix='_h',rsuffix='_m')
    same=data.beta_h*data.beta_m>0
    large=data.ratio_m.abs()>1.96
    r=data.rename(columns={'beta_h':'beta'}).set_index('id_h')
    assert r.index.is_unique
    same=same.to_numpy();large=large.to_numpy()
    assert (same&large).sum()==72 and large.sum()==113 and same.sum()==655 and len(r)==1200
    groups=dict(agree72=r[same&large],opposite41=r[~same&large],
               agree655=r[same],opposite545=r[~same],all1200=r,large113=r[large])
    return groups

def by_sign(d,ref,level):
    ids=ref.index.intersection(d.index)
    if level!='shared':
        ids=ids[d.loc[ids,'main' if level=='primary' else 'strong'].to_numpy()]
    return d.index.get_indexer(ids),ref.loc[ids]

def all_lower(v,n):
    # For each assignment, compute the smaller of the two arm-wise case differences
    # and the minimum after omitting any one donor from either side.
    import itertools
    base=[];drop=[]
    for s in itertools.combinations(range(v.shape[2]),n):
        p=v[:,:,list(s)]
        c=v[:,:,[i for i in range(v.shape[2]) if i not in s]]
        m=p.mean(2);k=c.mean(2)
        base.append((m-k).min(1))
        lo=(p.sum(2)-p.max(2))/(n-1)-k
        other=m-(c.sum(2)-c.min(2))/(c.shape[2]-1)
        drop.append(np.minimum(lo,other).min(1))
    return np.array(base),np.array(drop)

def assess(mat,info,ref,gene,counts):
    sgn=np.sign(ref.beta.to_numpy())
    z,t=scores(mat)
    effects=z[:,:,0]*sgn[:,None]
    s=np.where(sgn[:,None]>0,z[:,:,1],-z[:,:,2]).min(1)
    large=np.where(sgn[:,None]>0,z[:,:,3],-z[:,:,4]).min(1)
    for i,(hid,rec) in enumerate(ref.iterrows()):
        gene.append(dict(**info,gene=rec.gene_h,stable_id=hid,direction=int(sgn[i]),**dict(zip(ARMS,z[i,:,0])),
                     min_signed=effects[i].min(),min_single_omission=s[i],min_double_omission=large[i],
                     agree_arms=(effects[i]>0).sum(),opposite_arms=(effects[i]<0).sum()))
    for direction,pol in [('agree',1),('opposite',-1)]:
        a,b=[all_lower(x*(pol*sgn)[:,None,None],n) for x,n in zip(mat,[3,4])]
        assert np.allclose(np.minimum(a[0][0],b[0][0]),(pol*effects).min(1))
        if pol==1:assert np.allclose(np.minimum(a[1][0],b[1][0]),s)
        for i,what in enumerate(['both_arms','any_single_drop']):
            for threshold in [1.,1.1,1.2]:
                vals=np.minimum(a[i][:,None],b[i][None])
                num=(vals>np.log2(threshold)+1.e-12).sum(-1)
                counts.append(dict(**info,genes=len(ref),orientation=direction,require=what,threshold=threshold,
                       count=num[0,0],at_least=(num>=num[0,0]).sum(),allocations=num.size,
                       under_other_labels_median=np.median(num.ravel()[1:]),max_all=num.max()))

def evaluate(folder,cache,out):
    sets=pick(folder);allg=[];counts=[];gr=[];jr=[]
    for ver,d,a,b in data_versions(cache):
        if ver not in ['primary','tj','te']:continue
        for key,r in sets.items():
            if ver!='primary' and key!='agree72':continue
            for level in ['primary','shared','high'] if key in ('agree72','opposite41') else ['primary']:
                ix,ref=by_sign(d,r,level)
                info=dict(panel=key,level=level,version=ver)
                w=weights(ref)
                f=donor(a[ix],b[ix])
                if ver=='primary' and key in ('agree72','opposite41'):
                    assess(f,info,ref,allg,counts)
                for mode in (['equal','first','last','full'] if key=='agree72' and ver=='primary' else ['equal']):
                    turns=[alloc(scores_by_group(v,w),n) for v,n in zip(donor(a[ix],b[ix],mode),[3,4])]
                    for j,(lab,(_,_,row)) in enumerate(zip(['Ogura','Onodera'],turns)):
                        if mode=='full':
                            row={k:val for k,val in row.items() if k in ('arm_1','arm_2','average')}
                        g=scores(f)[1][:,j,0]
                        if mode=='equal':
                            row.update(same_sign=(ref.beta*g>0).sum(),rho=spearmanr(ref.beta,g).statistic)
                        gr.append(dict(**info,grouping=mode,study=lab,n_file=len(r),n=len(ref),higher_genes=(w>0).sum(),lower_genes=(w<0).sum(),**row))
                    if mode=='equal':
                        (y,x,_),(v,u,_)=turns
                        plus=np.minimum(x.min(1)[:,None],u.min(1)[None,:])
                        rr=joint_check(y,v,x,u)
                        jr.append(dict(**info,**rr,printed_direction_count=(plus>=plus[0,0]-1e-9).sum()))
    save(out,'consensus_genes',allg)
    save(out,'consensus_counts',counts)
    save(out,'consensus_panel',gr)
    save(out,'consensus_joint',jr)

if __name__=='__main__':
    evaluate(*sys.argv[1:])
