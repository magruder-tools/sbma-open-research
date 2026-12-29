"""Does an RNA direction from a separate mouse study reproduce in the diet experiment?"""
from shared import *
from blocks import ARMS,load
from bridge import read,factors
from itertools import product
import sys

def training(folder,pl,x):
    a,b,l=read(folder)
    k=l.ko_name.eq(l.aso_name)&l.ko_name.ne('')&l.ko_name.notna()
    k&=~l.ko_name.duplicated(keep=False)&~l.aso_name.duplicated(keep=False)
    k&=(a[l.i].min(1)>=10)&(b[l.j].min(1)>=10)
    J=l[k].set_index('ko_name')
    g=x.groupby(pl.GENE_SYMBOL).mean()
    n=x.groupby(pl.GENE_SYMBOL).size()
    J=J[J.index.isin(g.index)]
    assert J.index.is_unique and 'Sln' in J.index
    z={k:(np.log2(a[J.i]/factors(a)[k]),np.log2(b[J.j]/factors(b)[k])) for k in ('MR','CPM')}
    return g.loc[J.index],n.loc[J.index],z

def external(folder,pl,x):
    g,n,z=training(folder,pl,x)
    v,u=z['MR']
    d=u[:,4:8].mean(1)-u[:,:4].mean(1)
    r=u[:,8:].mean(1)-u[:,:4].mean(1)
    o=v[:,4:].mean(1)-v[:,:4].mean(1)
    return g,n,dict(disease=d,residual=r,treated_minus_affected=r-d,loss=o)

def stat(scores,L):
    a,c,b,d=[scores[L[k].dropna()].to_numpy() for k in ARMS]
    N=a.mean()-c.mean();H=b.mean()-d.mean()
    def drop(v):return (v.sum()-v)/(len(v)-1)
    lo=drop(a).min()-drop(c).max()-drop(b).max()+drop(d).min()
    hi=drop(a).max()-drop(c).min()-drop(b).min()+drop(d).max()
    w=L.dropna()
    k,c0,h,c1=[scores[w[j]].to_numpy() for j in ARMS]
    T=k-c0-h+c1
    signs=2*np.array(list(product((0,1),repeat=8)))-1
    perm=signs @ np.r_[k-h,c1-c0]/4
    assert np.isclose(perm[-1],T.mean())
    return dict(gap_n=N,gap_h=H,less=N-H,affected=b.mean()-a.mean(),controls=d.mean()-c.mean(),
               order_n=ordering(a,c)[0],order_h=ordering(b,d)[0],omit_lo=lo,omit_hi=hi,
               complete_n=(k-c0).mean(),complete_h=(h-c1).mean(),complete_less=T.mean(),
               block_min=drop(T).min(),block_max=drop(T).max(),within_positive=(T>0).sum(),
               flips_ge=(perm>=T.mean()-1e-12).sum(),flips_n=len(perm))

def run(folder,out):
    x,L,pl,f=load(folder,out)
    mat,num,directions=external(folder,pl,x)
    center=mat.sub(mat.mean(1),axis=0)
    summary=[];scores=[];genes=[]
    for label,v in directions.items():
        order=np.argsort(-abs(v),kind='stable')
        ids=mat.index.to_numpy()
        n=len(v)
        for name,w in [('all',v),('sign',np.sign(v)),('no_sln',v*(ids!='Sln')),
                   ('one_probe',v*(num.to_numpy()==1)),('top100',v*np.isin(np.arange(n),order[:100])),
                   ('top500',v*np.isin(np.arange(n),order[:500]))]:
            z=w/np.abs(w).sum()
            q=pd.Series(z @ center.to_numpy(),index=x.columns)
            summary.append(dict(direction=label,mode=name,n=int(np.count_nonzero(w)),sl_weight=z[ids=='Sln'][0],**stat(q,L)))
            for k,val in q.items():
                scores.append(dict(direction=label,mode=name,sample=k,score=val))
        for rank,i in enumerate(order[:100],1):
            genes.append(dict(direction=label,rank=rank,gene=ids[i],log2=v[i],probes=int(num.iloc[i])))
    write(out,'diet_transfer',summary)
    write(out,'diet_arrays',scores)
    write(out,'diet_weights',genes)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable checks')
    run(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
