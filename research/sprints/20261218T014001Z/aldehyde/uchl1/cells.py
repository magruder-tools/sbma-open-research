"""P59e,f,i. Classification diagnostics and measurement without target markers.
The local in-memory matrix is mouse RNA only. Outputs are study summaries.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr
import sys
from sn_input import matrices,qc,GENES,clusters
from integer import allocation
from threadpoolctl import threadpool_limits

BASE='Ttn Neb Dmd Ryr1 Obscn Myom1'.split()
ANCHOR='Uchl1 Sln Eda2r Aldh3a1 Nfkb2 Map3k14 Relb Eda Chrng Myog Ankrd1 Col22a1'.split()
HELD='Cacna2d4 Gdap1 Ky Map2k6 Pax2 Shroom3 Sh2d4a Gm28653 5730419F03Rik'.split()
ANAT='Mpz Pecam1 Pdgfra Ptprc Pax7 Acta1 Myh4 Myh2 Myh1 Ttn Rgs5'.split()
PLOT=ANCHOR+HELD+ANAT
CHECK=['MTJ','NMJ','113Q-myo','Ckm-hi']
W=('WT','AR113Q')


def marker_lists(cache,out):
    n,ct,tab=clusters.load(cache)
    official=pd.read_excel(clusters.get("nuc3",cache),sheet_name="Top25ClusterMarkers")
    a,b,_=allocation(cache)
    labels=list(a.index)
    d=pd.read_csv(out/'direction.csv',index_col='gene')
    assert len(d)==60 and len(d.index.unique())==60
    reserve=set(d.index)|set(GENES)|set(BASE)
    sets={}
    for label in labels:
        x=tab[tab.label==label].head(25).set_index('gene')
        assert len(x)==25 and x.avg_log2FC.min()>0
        assert set(x.index)==set(official.loc[official.cluster==x.cluster.iloc[0],"gene"])
        x=x[~x.index.isin(reserve|{'Aldoa','Marchf1'})&~x.index.str.startswith('mt-')]
        assert len(x)>=9
        sets[label]=x[['pct.1','pct.2']]
    pick=sorted(reserve.union(*(s.index for s in sets.values())))
    return sets,pick,d,a


def read(folder,cache,out):
    lists,pick,d,a=marker_lists(cache,out)
    zz=[]
    for i,group,x,ann in matrices(folder):
        valid=ann.gene.drop_duplicates(keep=False)
        y,genes,meta=qc(x,ann)
        assert not set(pick).intersection(ann.gene[ann.gene.duplicated(False)])
        missing=set(pick)-set(valid)
        assert missing.issubset({'Rn18s','Hprt1'})
        col=[k for k in pick if k not in missing]
        ix=pd.Series(genes.index,index=genes)
        use=[k for k in col if k in ix]
        # A feature measured in fewer than two barcodes of a sample
        # is absent after filtering, so its filtered count there is zero.
        values=pd.DataFrame(y[ix.loc[use].to_numpy()].T.toarray(),columns=use,dtype=np.int32)
        values=values.reindex(columns=col,fill_value=0)
        z=pd.concat([meta.assign(i=i,arm=group),values],axis=1)
        assert z.columns.is_unique and z.shape[0]==x.shape[1]
        zz.append(z)
    z=pd.concat(zz,ignore_index=True)
    z['struct']=(z[BASE].gt(0).sum(axis=1)>=3)&(z[BASE].sum(axis=1)>=10)
    assert len(z)==36007 and not z.isna().any().any()
    return z,lists,d,a


def eligible(z,low=300,mt=.1):
    return (z.genes.between(low,4000)&z.fraction.le(mt)).values


def scores(z,lists):
    # Calibrate scale on the fixed default set and apply to every barcode.
    ix=eligible(z)
    union=sorted(set().union(*(v.index for v in lists.values())))
    dat=z[union].values
    x=np.log1p(1e4*dat/z.umi.values[:,None])
    y=np.clip((x-x[ix].mean(axis=0))/np.maximum(x[ix].std(axis=0),.20),-4,4)
    zscores={};binary={};nmark={}
    loc={g:i for i,g in enumerate(union)}
    for name,r in lists.items():
        keys=[loc[g] for g in r.index]
        obs=dat[:,keys]>0
        nmark[name]=obs.sum(axis=1)
        zscores[name]=y[:,keys].mean(axis=1)
        # A deliberately simple contrast of observed versus background
        # detections. Genes are dependent. Do not treat the score as odds.
        a,b=np.clip(r.values.T,.005,.995)
        binary[name]=(obs @ np.log(a/b)+(~obs) @ np.log((1-a)/(1-b)))/len(a)
    return pd.DataFrame(zscores),pd.DataFrame(binary),pd.DataFrame(nmark)


def evaluate(z,method,actual,labels,selected):
    o=pd.crosstab(labels[selected],z.i[selected]).reindex(index=actual.index,columns=range(6),fill_value=0)
    p=o/o.sum(axis=0)
    q=actual/actual.sum(axis=0)
    tv=.5*abs(q.values-p.values).sum(axis=0)
    dif=p.iloc[:,3:].mean(axis=1)-p.iloc[:,:3].mean(axis=1)
    exp=q.iloc[:,3:].mean(axis=1)-q.iloc[:,:3].mean(axis=1)
    print(method,'TV',np.round(tv,3),'shift rho',round(spearmanr(dif,exp).statistic,3))
    print(p.loc[CHECK].round(3).to_string())
    cols=[]
    for j,k in enumerate(p.index):
        v=p.loc[k].values
        true=q.loc[k].values
        cols.append(dict(method=method,label=k,mean_WT=v[:3].mean(),mean_Q=v[3:].mean(),
                         observed=dif[k],target=exp[k],mean_abs_err=abs(v-true).mean(),
                         max_abs_err=abs(v-true).max(),n_WT=o.loc[k].values[:3].sum(),
                         n_Q=o.loc[k].values[3:].sum(),mean_tv=tv.mean()))
    return pd.DataFrame(cols)


def by_type(z,method,labels,selection):
    ix=np.asarray(selection)
    df=z.loc[ix,['i','arm','umi','genes','fraction']+PLOT].copy()
    df['label']=np.asarray(labels)[ix]
    res=[]
    for (tag,group),s in df.groupby(['label','arm']):
        units=s.groupby('i')
        count=units[PLOT].sum()
        depth=units.umi.sum()
        n=units.size()
        det=s[PLOT].gt(0).groupby(s.i).mean()
        cp=count.div(depth,axis=0)*1e6
        q=pd.DataFrame(dict(umis=count.sum(),n_pos=s[PLOT].gt(0).sum(),positive_rate=det.mean(),
                            cp_mean=cp.mean(),cp_min=cp.min(),cp_max=cp.max()))
        q.index.name='gene'
        res.append(q.reset_index().assign(method=method,label=tag,arm=group,n=len(s),
               median_umi=s.umi.median(),median_genes=s.genes.median(),median_mito=s.fraction.median(),
               subjects=len(count),smallest=n.min(),total_umi=s.umi.sum()))
    return pd.concat(res,ignore_index=True)


def classify(z,lists,actual,out):
    a,b,c=scores(z,lists)
    main=a.idxmax(axis=1)
    alt=b.idxmax(axis=1)
    ix=eligible(z)
    assert ix.sum()==26786
    fit=[];markers=[]
    for label,tag in [('mean',main),('binary',alt)]:
        fit.append(evaluate(z,label,actual,tag,ix))
        markers.append(by_type(z,label,tag,ix))
    print('agreed',np.mean(main[ix]==alt[ix]))
    for label,tag in [('struct',z.struct),('muscle',main.isin(clusters.myo)),
                      ('binary_muscle',alt.isin(clusters.myo)),('both_muscle',alt.isin(clusters.myo)&main.isin(clusters.myo)&z.struct),
                      ('both_without_MTJ',alt.isin(clusters.myo)&main.isin(clusters.myo)&z.struct&main.ne('MTJ')&alt.ne('MTJ')),
                      ('without_MTJ',main.ne('MTJ')),('all',np.ones(len(z),bool))]:
        markers.append(by_type(z,label,tag,ix))
    pd.concat(fit,ignore_index=True).to_csv(out/'frequency_check.csv',index=False,float_format='%.9g')
    marks=pd.concat(markers,ignore_index=True)
    marks.to_csv(out/'source_check.csv',index=False,float_format='%.9g')
    return a,b,c,main,alt,marks


if __name__=='__main__':
    with threadpool_limits(limits=1):
        folder,cache,out=map(Path,sys.argv[1:])
        z,lists,d,a=read(folder,cache,out)
        classify(z,lists,a,out)
