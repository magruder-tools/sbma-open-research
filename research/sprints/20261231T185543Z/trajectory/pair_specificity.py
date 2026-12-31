"""Explore how much of the three matched group signals is broad covariation."""
from pathlib import Path
from collections import defaultdict
import sys,itertools
import numpy as np
import pandas as pd
from mouse_pairing import triples,center,summary,cosine,chroms
from axis import allsamples,categories,preprocessing
from source import save

FOCUS=[('A_P7_WT','B_P7_WT'),('A_P7_AR97Q','B_P7_AR97Q'),('A_P7_ScrambleASO','B_P7_Scramble')]
ALT=[('A_P7_ARASO','B_P7_T'),('A_P7_Rest4ASO','B_P7_RestASO3')]

def nuisance(z,v):
    # Learn variation directions only from samples outside the potentially paired arms.
    not_in=set(sum(([l,r] for l,r in FOCUS),[]))
    d=np.hstack([center(z[v[k]].to_numpy()) for k in v if k not in not_in])
    assert d.shape[1]==24
    e,vectors=np.linalg.eigh(d.T @ d)
    e=e[::-1];vectors=vectors[:,::-1]
    assert e[15]>1.e-7 and abs(e[16])<1.e-7
    u=(d @ vectors[:,:16])/np.sqrt(e[:16])
    assert np.max(abs(u.T @ u-np.eye(16)))<1.e-8
    return u,e/e.sum()

def coords(score,key,storage):
    r,q=summary(score)
    storage.append(dict(**key,**r))

def contrasts(z,x,y,key,chrom,result):
    a=z[x].to_numpy()
    b=z[y].to_numpy()
    da=center(a);db=center(b)
    k=len(a)
    for higher,sgn in [('high',1),('low',-1)]:
        def extreme(z):
            u=sgn*z
            v=np.sort(u,axis=1)
            return u.argmax(1),v[:,-1]-v[:,-2]
        ax,dx=extreme(a);bx,dy=extreme(b)
        for cutoff in [1.1,1.25,1.5,2,3]:
            threshold=np.log2(cutoff)
            use=(dx>=threshold)&(dy>=threshold)
            hits=(ax==bx)&use
            counts=np.array([[np.sum((ax==i)&(bx==j)&use) for j in range(3)] for i in range(3)])
            perm=np.array([sum(counts[i,j] for i,j in enumerate(p)) for p in itertools.permutations(range(3))])
            assert hits.sum()==perm[0] and abs(perm.mean()-use.sum()/3)<1.e-8
            result['pair_outliers'].append(dict(**key,direction=higher,genes=k,min_gap_fold=cutoff,
                    eligible=use.sum(),same_suffix=hits.sum(),expect_permutation=perm.mean(),
                    alternative_max=perm[1:].max(),ties_or_more=(perm>=perm[0]).sum(),
                    chromosomes_matched=chrom[hits].nunique(),
                    hits_1=counts[0,0],hits_2=counts[1,1],hits_3=counts[2,2]))
            if cutoff!=1.5:continue
            # Keep both matches and misses, in order of larger minimum separation.
            for j in np.argsort(-np.minimum(dx,dy),kind='stable'):
                if not use[j]:continue
                result['pair_extremes'].append(dict(**key,direction=higher,symbol=z.index[j],chromosome=chrom.iloc[j],
                    top_suffix_x=ax[j]+1,top_suffix_y=bx[j]+1,fold_x=2**dx[j],fold_y=2**dy[j]))
    return da,db

def run(folder,other,out):
    meta,ann,d=allsamples(folder,other)
    _,mask,x=next(preprocessing(d,meta,categories(folder,d.index)))
    z=x.loc[mask]
    v=triples(meta)
    info=chroms(folder,z.index)
    u,e=nuisance(z,v)
    result=defaultdict(list)
    for a,b in FOCUS+ALT:
        key=dict(first=a,second=b)
        p,q=contrasts(z,v[a],v[b],key,info.chrom,result)
        for n in [0,1,3,5,10,16]:
            if n and (a,b) not in FOCUS:continue
            proj=u[:,:n]
            r=p-proj @ (proj.T @ p)
            s=q-proj @ (proj.T @ q)
            coords(cosine(r,s),dict(**key,remove=n,other_share=e[:n].sum(),
                       remaining_x=(r*r).sum()/(p*p).sum(),remaining_y=(s*s).sum()/(q*q).sum(),
                       independent_basis=(a,b) in FOCUS),result['pair_modes'])
        for name,sel in [('all',z.index==z.index),('low',d.loc[z.index].median(1)<5),
             ('high',d.loc[z.index].median(1)>=100),('coding',info.biotype.eq('protein_coding'))]+[
                 ('chr'+str(k),info.chrom.eq('chr'+str(k))) for k in range(1,20)]:
            coords(cosine(p[sel],q[sel]),dict(**key,scope=name,genes=sel.sum()),result['pair_by_set'])
    for key,rows in result.items():save(out,key,rows)
if __name__=='__main__':run(*sys.argv[1:])
