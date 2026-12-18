"""X03 and X04. Post hoc challenges to the X02 reference test."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from reference import fetch, make_map, core, books, extra
from baselines import normalize, PRIMARY, EXTERNAL

def pairs(a,r):
    """Average log(up/down) is the difference between mean logs. No offsets."""
    rows=[]
    for include_w in (True,False):
        arms=PRIMARY if include_w else PRIMARY[1:]
        x=pd.concat({n:a[n] for n in arms},axis=1,join='inner').join(
            pd.concat({'claims':r},axis=1),how='inner')
        m=pd.DataFrame({k:x[k].min(axis=1) for k in arms}).min(axis=1)
        q=pd.DataFrame({k:np.log2(x[k].where(x[k]>0)).mean(axis=1) for k in arms})
        for cat,mask in [('total',x.claims.type=='Totally rescued'),('all',x.claims.type.notna())]:
            for cut in (0,1,4,9,19):
                ok=(m>cut)&mask
                up=q[ok&(x.claims.disease>0)]
                down=q[ok&(x.claims.disease<0)]
                c={k:up[k].to_numpy()[:,None]-down[k].to_numpy()[None,:] for k in arms}
                for refs in [([n]) for n in arms if n not in ['D','T']]+[EXTERNAL]:
                    start=np.ones(c['D'].shape,bool)
                    towards=start.copy()
                    for ref in refs:
                        start &= c['D']>c[ref]
                        towards &= (np.abs(c['T']-c[ref])<np.abs(c['D']-c[ref]))
                    z=dict(list=cat,with_W=include_w,min_strict=cut,
                           baseline='+'.join(refs),n_up=len(up),n_down=len(down),
                           n_pairs=start.size,initial_above=start.sum(),improve=towards.sum(),
                           passes=(start&towards).sum(),frac=(start&towards).mean() if start.size else np.nan)
                    if len(refs)==1 and start.size:
                        z.update(median_D_minus_B=np.median(c['D']-c[ref]),
                                 median_T_minus_B=np.median(c['T']-c[ref]))
                    rows.append(z)
    return pd.DataFrame(rows)

def transfer(a,b):
    """Select disease-correcting changes before using any external controls for scoring.
    Matched gene space for both studies. Counts-per-million within libraries."""
    study={'GSE193539':('W','D','T'),
           'GSE305395':('KI52wWT','KI52wAR113Q','KI52wASO')}
    data={**a,**b}
    rows=[]
    for primary,refs in [('X02',EXTERNAL),('TA',['TAWT']),('all_three',EXTERNAL+['TAWT'])]:
        samples={k:data[k] for k in sum(map(list,study.values()),[])+refs}
        for method in ('meanCPM','medianRatio'):
            q,cpm=normalize(samples,method)
            for s,(w,d,t) in study.items():
                eligible=pd.DataFrame({k:cpm[k].mean(axis=1) for k in (w,d,t)}).max(axis=1)>=1
                initial=q[d]-q[w]
                tx=q[t]-q[d]
                resid=q[t]-q[w]
                agree=np.ones(len(q),bool)
                closer=agree.copy()
                for k in refs:
                    agree&=(initial*(q[d]-q[k])>0).to_numpy()
                    closer&=((q[t]-q[k]).abs()<(q[d]-q[k]).abs()).to_numpy()
                for disease in (.5,1,2):
                    for drug in (.25,.5,1):
                        keep=eligible&(initial.abs()>=disease)&(tx.abs()>=drug)&(initial*tx<0)&(resid.abs()<=initial.abs()*.5)
                        for direct,direction in [('all',True),('up',initial>0),('down',initial<0)]:
                            i=(keep & direction).to_numpy()
                            n=i.sum()
                            rows.append(dict(controls=primary,norm=method,study=s,n_genes=len(q),
                                             disease_cut=disease,tx_cut=drug,sign=direct,n=n,
                                             agree_sign=(i&agree).sum(),passes=(i&agree&closer).sum(),
                                             fraction=(i&agree&closer).sum()/n if n else np.nan))
    return pd.DataFrame(rows)

def run(a,b,r,out):
    out.mkdir(exist_ok=True, parents=True)
    pairs(a,r).to_csv(out/'ratios.csv',index=False,float_format='%.8g')
    transfer(a,b).to_csv(out/'cross_study.csv',index=False,float_format='%.8g')

if __name__=='__main__':
    folder,out=map(Path,sys.argv[1:3])
    fetch(folder)
    mp,ann=make_map(folder)
    a,info=core(folder,mp)
    run(a,extra(folder),books(folder),out)
