"""Post-selection checks. No spot-level null P values."""
from pathlib import Path
import numpy as np
import pandas as pd
from spatial_input import reader,get
from spatial import blocks,pair
import sys

FOCUS='Sln Uchl1 Myh2 Myh4 Ckm Ankrd1 Mymk Eda2r Myog Runx1 Chrng Fbxo32 Aif1l Ifitm3 Cdkn1a'.split()
MAT='Ckm Tnni2 Tnnc2 Tnnt3 Myh1 Myh2 Myh4 Acta1 Ttn Mylpf Atp2a1'.split()
STROMA='Pdgfra Col1a1 Pecam1 Ptprc'.split()
LOSS='Myog Chrng Runx1 Chrna1 Ankrd1 Mymk'.split()


def partial(m,w,u,b,control):
    # Design columns are intercepts per tile, log depth and named RNA fractions.
    d=np.column_stack([np.eye(b.max()+1)[b],np.log(w),control.T/w[:,None]*1e4])
    x=np.vstack([u,m]).T/np.sqrt(w)[:,None]
    z=d*np.sqrt(w)[:,None]
    res=x-z @ np.linalg.lstsq(z,x,rcond=1e-10)[0]
    n=np.linalg.norm(res,axis=0)
    return ((res[:,0] @ res)/np.maximum(n*n[0],1e-18))[1:]


def main(folder,out):
    loo=[]
    for k in ['naive','depth','local']:
        z=pd.read_csv(out/f'{k}.csv',index_col=0).drop(columns='mean')
        for section in z:
            tr=z.drop(columns=section).mean(axis=1)
            rank=z[section].rank(ascending=False)
            loo.append([k,section,tr.idxmax(),rank[tr.idxmax()],rank.Sln,rank[tr.nlargest(25).index].median()])
    pd.DataFrame(loo,columns='type omitted train_first test_rank Sln_rank median_rank_of_top25'.split()).to_csv(out/'leave_out.csv',index=False)
    results=[]
    for section,x,a,y in reader(folder):
        if not section.startswith('SOD'):continue
        def genes(L):return np.array([get(g,x,a)for g in L])
        m=genes(FOCUS)
        u=get('Aldh3a1',x,a)
        w=np.asarray(a.sum(axis=0),dtype=float).ravel()
        t=np.asarray(a.sum(axis=1)).ravel()
        abundant=t>=np.sort(t)[-100]
        omit=abundant|np.char.startswith(x.astype(str),'mt-')|np.isin(x,MAT+FOCUS+['Aldh3a1'])
        other=np.asarray(a[~omit].sum(axis=0),dtype=float).ravel()
        assert other.min()>0
        zero=np.zeros(len(w),int)
        b=next(blocks(y))[1]
        den=[('total',w),('omit_top100_and_markers',other)]
        values={}
        for name,v in den:
            values[name]=pair(m,v,u,zero)
            values[name+'_local']=pair(m,v,u,b)
        values['no_norm']=pair(m,np.ones(len(w)),u,zero)
        values['presence_both']=pair((m>0).astype(float),np.ones(len(w)),(u>0).astype(float),pd.qcut(w,10,labels=False,duplicates='drop'))
        for cov,g in [('muscle',MAT+STROMA),('plus_response',MAT+STROMA+LOSS)]:
            z=partial(m,w,u,b,genes(g))
            values[cov]=np.where(np.isin(FOCUS,g),np.nan,z)
        for j,g in enumerate(FOCUS):
            results.append([section,g,*[r[j] for r in values.values()]])
    r=pd.DataFrame(results,columns=['section','gene',*values])
    r.to_csv(out/'alternative.csv',index=False,float_format='%.8g')
    print(r[r.gene=='Sln'].round(3).to_string(index=False))
    print(r.groupby('gene')[list(values)].mean().round(3).to_string())


if __name__=='__main__':main(*map(Path,sys.argv[1:]))
