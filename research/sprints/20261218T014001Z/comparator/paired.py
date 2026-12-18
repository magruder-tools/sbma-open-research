"""Post hoc X03 and X04. Direct geometric ratios and direction balance, same libraries."""
import math
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from reference import fetch, make_map, core, books, extra

def check(a,b,r,out):
    arms=['W','D','T','Mveh','midWT']
    eligible=r.index[r.type.eq('Totally rescued')]
    for g in arms:
        x=a[g]
        eligible=eligible.intersection(x.index[x.min(axis=1)>0])
    up=sorted(eligible[r.loc[eligible].disease.gt(0)])
    dn=sorted(set(eligible)-set(up))
    assert (len(up),len(dn))==(109,59)
    pairs={}
    bal=[]
    for g in arms:
        x=a[g]
        u=x.loc[up].to_numpy()
        v=x.loc[dn].to_numpy()
        # Compute up/down ratios within each individual library before any averaging.
        z=np.log2(u[:,None,:]/v[None,:,:])
        ratios=z.mean(axis=2)
        score=z.mean(axis=(0,1))
        pairs[g]=ratios
        bal.append(dict(group=g,n_libraries=x.shape[1],n_genes=len(eligible),mean=score.mean(),
                        min=score.min(),max=score.max(),sd=score.std(ddof=1),
                        first_up=up[0],first_down=dn[0],first_log_ratio=ratios[0,0]))
    hits={}
    for g in ['W','Mveh','midWT']:
        # Midpoint above reference and downward movement iff D above it and closer afterward.
        hits[g]=(pairs['T']<pairs['D'])&((pairs['D']+pairs['T'])/2>pairs[g])
    assert [int(v.sum()) for v in hits.values()]==[6422,279,86]
    assert int((hits['Mveh']&hits['midWT']).sum())==5
    pd.DataFrame(bal).to_csv(out/'balance.csv',index=False,float_format='%.8g')
    # Independent coding on the primary X04 gene set. Exclude no small contrast post hoc.
    other=['KI52wWT','KI52wAR113Q','KI52wASO']
    d={**a,**b}
    ids=sorted(set.intersection(*(set(d[k].index) for k in arms+other)))
    val={}
    for k in arms+other:
        x=d[k].loc[ids].to_numpy()
        u=1e6*x/np.sum(x,axis=0)
        val[k]=np.log2(np.average(u,axis=1)+0.5)
    rows=[]
    for w,m,t in (arms[:3],other):
        W,D,T=(val[q] for q in (w,m,t))
        ok=(np.maximum.reduce([D,T,W])>=math.log2(1.5)) & (abs(D-W)>=1) & (abs(T-D)>=.5) & (abs(T-W)<=.5*abs(D-W))
        # Above filter makes an opposing treatment sign compulsory.
        mid=(D+T)/2
        high=(D>W)&(mid>np.maximum(val['Mveh'],val['midWT']))
        low=(D<W)&(mid<np.minimum(val['Mveh'],val['midWT']))
        n=ok.sum()
        rate=((high|low)&ok).sum()/n
        assert (n,((high|low)&ok).sum()) in [(3937,64),(413,271)]
        balanced=.5*((high&ok).sum()/(ok&(D>W)).sum()+(low&ok).sum()/(ok&(D<W)).sum())
        rows.append(dict(study_wt=w,eligible=n,pooled_rate=rate,equal_weight_signs=balanced))
    pd.DataFrame(rows).to_csv(out/'balance_study.csv',index=False,float_format='%.8g')

if __name__=='__main__':
    folder,out=map(Path,sys.argv[1:3])
    fetch(folder)
    out.mkdir(exist_ok=True,parents=True)
    mp,ann=make_map(folder)
    a,info=core(folder,mp)
    check(a,extra(folder),books(folder),out)
