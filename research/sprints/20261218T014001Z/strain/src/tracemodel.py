"""X12e. Does the small muscle component resemble one of the study groups?"""
from pathlib import Path
import numpy as np,pandas as pd
import sys,os
from scipy.optimize import nnls
from extension import table,setup,write,download,root,fetch_common
from reference import fetch,make_map,core,extra
external='Mveh Fveh youngWT midWT youngMut midMut TAWT TAMut TAA BMPWT BMPMut BMPA KI52wWT KI52wAR113Q KI52wASO KI26wWT KI26wAR113Q KI5wWT KI5wAR113Q'.split()
individual='D1 D2 D3 T1 T2 T3 T4 T5'.split()
def inputs(cache,x):
    fetch_common(cache)
    fetch(x)
    mp,ann=make_map(x)
    info=setup(cache)
    info['chr']=ann.chr
    observed=pd.read_csv(root/'results'/'x12_genes.csv')
    info['old']=info.index.isin(observed.gene)|info.m05.eq(True)
    controls=[]
    for r in table('results/mnsources.tsv'):
        if r['label']!='MN1':continue
        download(r,cache)
        s=pd.read_csv(cache/r['file'],sep='\t',index_col=0,comment='#').iloc[:,-1]
        assert s.index.is_unique
        controls.append((1e6*s/s.sum()).rename(r['gsm']))
    assert len(controls)==2
    m=pd.concat(controls,axis=1,join='inner')
    info['mn1']=m.mean(1)
    info['peak']=m.max(1)
    c,_=core(x,mp)
    c.update(extra(x))
    assert set(c)==set(external)|{'W','D','T'}
    for k,v in c.items():
        q=1e6*v/v.sum()
        if k in ['W','D','T']:
            np.testing.assert_allclose(info[k].dropna(),q.mean(1).loc[info[k].dropna().index],rtol=1e-10,atol=1e-10)
            for i in range(q.shape[1]):info[k+str(i+1)]=q.iloc[:,i]
        else:info[k]=q.mean(1)
    return info

def fit(x,y,method):
    if method=='ols':
        if x.shape[1]>1:return nnls(x,y)[0]
        d=x[:,0]
        return np.asarray([d @ y/(d @ d)])
    assert x.shape[1]==1
    d=x[:,0];ok=d>0
    v=y[ok]/d[ok]
    if method=='lad':
        j=np.argsort(v)
        w=d[ok][j]
        return np.asarray([v[j][np.searchsorted(np.cumsum(w),w.sum()/2)]])
    if method=='sum':return np.asarray([y.sum()/d.sum()])
    raise ValueError(method)
def tests(y,x,chrom,m):
    beta=fit(x,y,m)
    result=dict(in_abs=np.abs(y-x @ beta).sum(),in_l2=np.linalg.norm(y-x @ beta))
    for tag,folds in [('gene',np.arange(len(y))),('chrom',chrom)]:
        yh=np.full(len(y),np.nan)
        for v in np.unique(folds):
            ok=folds!=v
            b=fit(x[ok],y[ok],m)
            yh[~ok]=x[~ok] @ b
        assert np.isfinite(yh).all()
        result[tag+'_abs']=np.abs(y-yh).sum()
        result[tag+'_l2']=np.linalg.norm(y-yh)
        result[tag+'_sqrt']=np.abs(np.sqrt(y)-np.sqrt(yh)).sum()
    return beta,result

def analyze(info,out):
    records=[];coeff=[];panels=[];genes=[];pergene=[]
    for cutoff,mn,who in [(10,1,'mn1'),(4,1,'mn1'),(20,1,'mn1'),(10,0,'mn1'),(10,1,'peak'),(10,2,'mn1')]:
        favored=cutoff==10 and mn==1 and who=='mn1'
        for less in [True,False]:
            key=dict(min_enrichment=cutoff,mn_rule=who,mn_limit=mn,exclude_inspected=less)
            ok=info.strength.ge(cutoff)&info[who].le(mn)&info.W.notna()
            if less:ok&=~info.old
            t=info[ok].dropna(subset=external)
            tags=dict(**key,n_eligible=ok.sum(),n=len(t))
            panels.append(dict(**tags,n_chrom=t.chr.nunique(),**{'cpm_'+k:t[k].sum() for k in ['W','D','T']}))
            if len(t)<5:continue
            if favored and not less:
                for name,v in t.iterrows():
                    genes.append(dict(gene=name,**{k:v[k] for k in ['symbol','chr','strength','mn1','peak','old','W','D','T']},
                                      ratio=v.W/v.D if v.D else None))
            for target in (['W','W1','W2','W3','W4'] if favored else ['W']):
                y=t[target].values
                sources=['D','T','D T']+external
                if favored:sources+=individual+['D1 D2 D3',' '.join(individual)]
                for model in sources:
                    names=model.split()
                    x=t[names].values
                    for method in (['ols','lad','sum'] if len(names)==1 and target=='W' and favored else ['ols']):
                        beta,r=tests(y,x,t.chr.to_numpy(dtype=str),method)
                        meta=dict(**tags,target=target,source=model,loss=method)
                        records.append(dict(**meta,**r))
                        for n,k in enumerate(names):coeff.append(dict(**meta,component=k,coefficient=beta[n]))
                        if favored and target=='W' and method=='ols' and model in ['D','T','KI52wASO']:
                            for i,idx in enumerate(t.index):
                                take=np.arange(len(t))!=i
                                b=fit(x[take],y[take],method)
                                pergene.append(dict(exclude_inspected=less,source=model,gene=idx,symbol=t.symbol.iloc[i],observed=y[i],
                                    predicted=x[i] @ b,scale=b[0]))
    write(records,out/'x12_fit.csv')
    write(coeff,out/'x12_scale.csv')
    write(panels,out/'x12_panels.csv')
    write(genes,out/'x12_expression.csv')
    write(pergene,out/'x12_holdout.csv')

def run(cache,x,scratch,out):
    for d in [cache,x,scratch,out]:assert root not in d.parents and root!=d
    os.chdir(scratch)
    info=inputs(cache,x)
    analyze(info,out)
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
