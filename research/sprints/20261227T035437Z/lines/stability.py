"""Three independent diagnostics: universal-pair screen, label stress, deletions.
The only resampling units here are libraries within line-by-condition groups.
Observed assignment is always the last of the six two-line combinations.
"""
from pathlib import Path
from itertools import product,combinations
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import sys
from source import matrix,reported,normalizations,mapping,publish
from contrasts import assess,MARGIN,collapse,sensitivity
from split import score

LABELS=tuple(range(4))
OBS=(2,3)


def allpairs(level,covered,cases):
    """Sign must agree in both pairs of opposite corners.
    Diagonal sums of vehicle gaps agree, so agreement implies a common sign.
    """
    comp=tuple(c for c in LABELS if c not in cases)
    first=comp[0]
    s=np.sign(level[:,cases[0],0]-level[:,first,0])
    yes=covered.all(1)
    for j in cases:
        f=s*(level[:,j,0]-level[:,j,1])
        yes &= f>1
        for i in comp:
            gap=s*(level[:,j,0]-level[:,i,0])
            c=s*(level[:,i,0]-level[:,i,1])
            end=s*(level[:,j,1]-level[:,i,1])
            yes &= (gap>1)&(f<2*gap)&(f-c>=MARGIN)&(np.abs(end)<=.5*gap)
    return yes


def literal(level,covered,cases):
    """Slow replay of four discovery/held-out rotations for a self-check."""
    comp=tuple(c for c in LABELS if c not in cases)
    count=np.zeros(len(level),int)
    ds=[]
    for i,j in product([0,1],repeat=2):
        a=[comp[i],cases[j]]
        b=[comp[1-i],cases[1-j]]
        d,k,p=score(level[:,a,:],level[:,b,:],covered[:,a].all(1),details=True)
        count[k]+=p
        ds.append(d)
    return count==4,ds


def labelcheck(level,covered,out):
    roles=list(combinations(LABELS,2))
    result=[]
    for k,cs in enumerate(roles):
        for mask in range(16):
            flip=[j for j in LABELS if (1<<j)&mask]
            v=level.copy()
            v[:,flip,:]=v[:,flip,::-1]
            rec=allpairs(v,covered,cs)
            chk,folds=literal(v,covered,cs)
            assert np.array_equal(rec,chk)
            result.append(dict(allocation='observed' if cs==OBS else 'alt'+str(k+1),swap_mask=mask,
                               swapped=len(flip),recurrent=rec.sum(),
                               median_ctrl125=np.median([f['ctrl_125']/f['selected'] for f in folds]),
                               median_joint=np.median([f['joint']/f['selected'] for f in folds])))
    df=pd.DataFrame(result)
    publish(df,out,'block_swaps')
    print('Role allocations with treatment labels intact')
    print(df[df.swap_mask==0].round(3).to_string(index=False),flush=True)
    return allpairs(level,covered,OBS)


def check_fixed(z,selection,idx):
    block=z[idx]
    # A separate calculation, compared with assess() on full data.
    sign=np.sign(selection.d.to_numpy())[:,None]
    other=~selection.exception.to_numpy()
    a=block[:,:2,:]
    b=block[:,2:,:]
    u=(a[:,:,0]-a[:,:,1])*sign
    v=(b[:,:,0]-b[:,:,1])*sign
    r0=(b[:,:,0]*sign).min(1)>(a[:,:,0]*sign).max(1)
    r1=(v>0).all(1)&(v.min(1)>u.max(1))
    gaps=b.mean(1)-a.mean(1)
    half=np.abs(gaps[:,1])<=.5*np.abs(gaps[:,0])
    ctrl=(u>0).all(1)&other
    large=(u>=MARGIN).all(1)&other
    return np.column_stack([r0&r1&half,ctrl,large])


def recompute(x,ix):
    # All 16 retained libraries are used to re-estimate size factors.
    # NumPy groups the two retained libraries in each line and condition.
    left=x[ix,:]
    pos=left[:,(left>0).all(0)]
    assert pos.shape[1]>10000
    factors=np.median(pos/np.exp(np.log(pos).mean(0)),axis=1)
    a=np.log2(.5+left/factors[:,None])
    n=a.shape[1]
    levels=a.reshape(4,2,2,n).mean(2).transpose(2,0,1)
    covered=(left.reshape(4,4,n).sum(1)>=40).T
    return levels,covered


def run(cache,out):
    x,m,names=matrix(cache)
    _,r=reported(cache)
    ids,_=mapping(names,r.index)
    idx=x.index.get_indexer(list(ids.values()))
    assert np.all(idx>=0)
    seq=m.sort_values(['line','drug','rep']).index
    assert list(m.loc[seq].rep)==list('123')*8
    raw=np.ascontiguousarray(x[seq].values.T)
    full=collapse(next(normalizations(x))[1],m)
    covered=(raw.reshape(4,6,-1).sum(1)>=60).T
    hits=labelcheck(full,covered,out)
    print('Recurrent at full depth',names.loc[hits].to_dict(),flush=True)
    base=check_fixed(full,r,idx)
    p=assess(full[idx],r.d)
    higher=np.column_stack([p['rule'],p['control_both']&~r.exception,p['control_both_1p25']&~r.exception])
    assert np.array_equal(base,higher)
    print('Full fixed screen',base.sum(0),flush=True)
    # A line may or may not have been processed as exposure pairs.
    # Test every deletion, with a second tally restricted to matched deletions.
    deletion=np.array(list(product(range(3),repeat=8)),dtype=int)
    kept=np.arange(24).reshape(1,8,3)%3!=deletion[:,:,None]
    columns=np.nonzero(kept.reshape(len(kept),-1))[1].reshape(len(kept),16)
    matched=(deletion[:,0::2]==deletion[:,1::2]).all(1)
    assert matched.sum()==3**4 and len(columns)==3**8
    counts=np.zeros((2,len(x)),int)
    parts=np.zeros((2,len(r),3),int)
    summaries=[]
    match=np.flatnonzero(hits)
    for i,ix in enumerate(columns):
        lev,cov=recompute(raw,ix)
        ok=allpairs(lev,cov,OBS)
        if i in {0,1,299,2172,3280,6161,6560}:
            chk,_=literal(lev,cov,OBS)
            assert np.array_equal(ok,chk)
        fixed=check_fixed(lev,r,idx)
        counts[0]+=ok
        parts[0]+=fixed
        if matched[i]:
            counts[1]+=ok
            parts[1]+=fixed
        summaries.append([matched[i],ok.sum(),ok[match].sum(),*fixed.sum(0)])
        if i%400==0:print(datetime.now(timezone.utc).isoformat()[:19],i+1,'of',len(columns),flush=True)
    cols=['matched','recurrent','kept_original','rule','ctrl_fav','ctrl_125']
    table=pd.DataFrame(summaries,columns=cols)
    tab=[]
    for lab,t in [('all',table),('paired',table[table.matched])]:
        for key in cols[1:]:
            u=t[key]
            tab.append(dict(mode=lab,statistic=key,choices=len(u),min=u.min(),
                       q025=u.quantile(.025),median=u.median(),q975=u.quantile(.975),max=u.max(),mean=u.mean()))
    d=pd.DataFrame(tab)
    publish(d,out,'deletions')
    print(d.round(3).to_string(index=False))
    var=pd.DataFrame({'id':x.index,'symbol':names.to_numpy(),'original':hits,'kept_all':counts[0],'kept_paired':counts[1]})
    var=var[hits|(var.kept_all>0)].sort_values(['original','kept_all','id'],ascending=[False,False,True])
    print('Any recurrent',len(var),'\n',var.head(8).to_string(index=False))
    publish(var,out,'recurrent')
    res=pd.DataFrame({'gene':r.index,'exception':r.exception.values})
    for j,key in enumerate(['rule','ctrl_fav','ctrl_125']):
        res[key]=base[:,j]
        res[key+'_all']=parts[0,:,j]
        res[key+'_paired']=parts[1,:,j]
    publish(res,out,'deletion_genes')


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions enabled')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
