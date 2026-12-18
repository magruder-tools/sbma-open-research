"""P57h · Location and measurement checks, mouse cross sections only."""
from spatial_input import reader, get
import sys
import numpy as np
from pathlib import Path
import pandas as pd
import scipy.sparse as sparse
from scipy.spatial import cKDTree

PANEL="""Aldh3a1 Ankrd1 Mymk Myh7 Myh2 Myh1 Myh4 Eda2r Myog Chrng Chrna1 Chrne Musk Ncam1 Runx1 Gadd45a Hdac4
Fbxo32 Trim63 Ddit4 Atf3 Myh3 Myh8 Myl4 Tnnt2 Nqo1 Sln S100a1 Acta1 Ckm Ttn Dmd Hprt Gapdh Rplp0 Rpl13a Tbp
Ldha Tnni1 Tnni2 Tnnt1 Cox6a2 Mb Ppargc1a Sdha Cs Amd1 Smox Odc1 Sat1 Srm Sms Pdgfra Pecam1 Kdr Myf5 Pax7 Ptprc
Adgre1 Mpz S100b Plp1 Krt8 Krt18 Dcn Lum Fap Col1a1 Pdgfrb Cdh5 Postn Csrp3 Cryab Lgals3 Apoe Aqp4 Myom3 Xirp1
Gpx1 Hmox1 Fgf21 Rrad Gdf5""".split()
MARKERS=['Ankrd1','Myh7','Myh2','Myh4','Mymk']
EXTRA=['Eda2r','Myog','Chrng','Runx1','Fbxo32','Trim63','Sln','Ckm','Ttn','Pdgfra','Rplp0','Amd1','Smox']
T='Aldh3a1'


def blocks(y):
    # Adjacent spots are 2 units apart on this hexagonal lattice.
    for m,n in [(6,10),(4,6),(10,16)]:
        for offset in [0,1]:
            unit=np.array([m,n])
            b=np.unique((y+offset*unit//2)//unit,axis=0,return_inverse=True)[1].ravel()
            yield f'{m}x{n}_shift{offset}',b


def residual(a,w,u,label):
    # Association across spots of transcript fractions weighted by usable UMI.
    # Equivalently correlate raw gene counts divided by sqrt(w) after removing
    # sqrt(w) times each block's observed expression rate. U is the target count.
    n=w.size
    bx=sparse.csr_matrix((np.ones(n),(np.arange(n),label)),shape=(n,1+max(label)))
    lw=(w @ bx).ravel()
    v=u/w-(u @ bx/lw)[label]
    total=np.dot(u,v)
    if total<1e-12:return np.full(a.shape[0],np.nan)
    num=a @ v
    v0=a.power(2) @ (1/w)
    v1=(a @ bx).power(2) @ (1/lw)
    den=v0-v1
    return np.divide(num,np.sqrt(np.maximum(den,0)*total),out=np.full(len(num),np.nan),where=den>1e-12)


def pair(a,w,u,b):
    # Same weighted correlation using explicit residuals, restricted to chosen rows.
    z=np.bincount(b,w)
    y=(u/w-(np.bincount(b,u)/z)[b])*np.sqrt(w)
    x=(a/w-(np.vstack([np.bincount(b,i) for i in a])/z)[:,b])*np.sqrt(w)
    norm=np.sqrt((x*x).sum(axis=1)*(y@y))
    return np.divide(x @ y,norm,out=np.full(len(a),np.nan),where=norm>1e-15)


def rates(w,u,x):
    # A positive spot / zero spot comparison, then tails of normalized expression.
    positive=x>0
    def rate(q):
        return u[q].sum()/w[q].sum()*1e6 if w[q].sum()else np.nan
    value=x/w
    lo,hi=np.quantile(value,[.25,.75])
    high=(value>=hi)&positive
    low=(value<=lo)&~high
    return [int(sum(positive)),rate(positive),rate(~positive),rate(high),rate(low),
            float(u[positive].sum()/u.sum()),float(w[positive].sum()/w.sum())]


def main(folder,out):
    totals={}; target=[]; stability=[]; allsets=[]; checks=[]
    for k,x,a,y in reader(folder):
        s=pd.Series(np.asarray(a.sum(axis=1)).ravel(),index=x).groupby(level=0).sum()
        totals[k]=s*1e6/a.sum()
        if not k.startswith('SOD_'):continue
        assert np.all((y[:,0]-y[:,1])%2==0)
        w=np.asarray(a.sum(axis=0),dtype=float).ravel()
        u=get(T,x,a)
        assert w.min()>0
        a=a.astype(float)
        assert pd.Index(x).is_unique or all(sum(x==g)==1 for g in PANEL)
        mask=~pd.Index(x).duplicated(False)
        pos=np.array([list(x).index(g) for g in PANEL])
        sub=a[pos].toarray()
        assert np.all(sub[0]==u)
        base=np.zeros(len(u),int)
        b=dict(blocks(y))
        bkeys=list(b)
        b['none']=base
        b['depth10']=pd.qcut(w,q=10,duplicates="drop",labels=False)
        scores={t:residual(a,w,u,l) for t,l in b.items()}
        for t,l in b.items():
            test=pair(sub,w,u,l)
            assert np.allclose(test,scores[t][pos],atol=1e-7,equal_nan=True)
            assert abs(scores[t][pos[0]]-1)<1e-8
        q=pd.DataFrame(dict(gene=x[mask],section=k,total=np.asarray(a.sum(1)).ravel()[mask],
                            naive=scores['none'][mask],local=scores[bkeys[0]][mask],
                            depth=scores['depth10'][mask]))
        allsets.append(q)
        loc=np.array([scores[t][pos] for t in bkeys])
        coords=y*np.array([np.sqrt(3),1.])
        adj=cKDTree(coords).sparse_distance_matrix(cKDTree(coords),2.01).tocsr()
        adj.data=(adj.data>0).astype(float)
        adj.eliminate_zeros()
        assert max(np.asarray(adj.sum(axis=0)).ravel())==6
        f=u-w*u.sum()/sum(w)
        checks.append([k,len(u),int(u.sum()),int(sum(u>0)),int(max(u)),
                       int(sum(f*(adj @ f)>0)),float(f @ (adj @ f)/(f @ f)*len(f)/adj.sum()),
                       float((u>0) @ (adj @ (u>0))/adj.sum())])
        # Delete a rectangular tile at a time and recompute the whole-section coefficient.
        omitted=[]
        for l in np.unique(b[bkeys[0]]):
            take=b[bkeys[0]]!=l
            omitted.append(pair(sub[:,take],w[take],u[take],base[take]))
        omitted=np.vstack(omitted)
        for j,g in enumerate(PANEL[1:],1):
            target.append([k,g,*rates(w,u,sub[j])])
            stability.append([k,g,int(sum(sub[j])),scores['none'][pos[j]],scores['depth10'][pos[j]],
                              scores[bkeys[0]][pos[j]],min(loc[:,j]),max(loc[:,j]),min(omitted[:,j]),max(omitted[:,j])])
    t=pd.DataFrame(totals)
    t.reindex(PANEL).to_csv(out/'panel.csv',float_format='%.8g')
    z=np.log2(t+1); keep=z.ge(3).all(axis=1)
    z[keep].corr().to_csv(out/'correlation.csv',float_format='%.7g')
    print('Shared genes at least 7 UMI per million in all matrices',sum(keep))
    print(t.loc[['Ankrd1','Eda2r','Chrng','Myog','Fbxo32','Trim63','Amd1','Smox']].iloc[:,7:12].round(2).to_string())
    r=pd.DataFrame(target,columns='section gene positive_spots positive_cpm zero_cpm high_cpm low_cpm fraction_target fraction_depth'.split())
    r.to_csv(out/'location.csv',index=False,float_format='%.8g')
    st=pd.DataFrame(stability,columns='section gene marker_count global_r depth_r block_r min_block_r max_block_r min_delete_r max_delete_r'.split())
    st.to_csv(out/'stability.csv',index=False,float_format='%.8g')
    print(st[st.gene.isin(MARKERS+EXTRA)].pivot(index='gene',columns='section',values='block_r').round(3).to_string())
    pd.DataFrame(checks,columns='section n umi nonzero max positive_local_product_count moran_residual adjacent_nonzero_fraction'.split()).to_csv(out/'cluster.csv',index=False,float_format='%.8g')
    m=pd.concat(allsets)
    h=m.pivot(index='gene',values='total',columns='section')
    genes=h.index[h.ge(100).all(axis=1)].difference([T])
    print('Genes with 100+ UMI per section',len(genes))
    for key in ['naive','local','depth']:
        p=m.pivot(index='gene',values=key,columns='section').loc[genes]
        p['mean']=p.mean(axis=1)
        p=p.sort_values('mean',ascending=False)
        p.to_csv(out/f'{key}.csv',float_format='%.8g')
        print(key,list(p.index[:12]),list(p.index[-12:]))
        print('Panel ranks',[(i,p.index.get_loc(i)+1)for i in MARKERS+EXTRA if i in p.index])


if __name__=='__main__':main(*map(Path,sys.argv[1:]))
