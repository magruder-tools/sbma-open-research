"""External marker groups from GSE132040, ages three and six months."""
import gzip,re,sys
from pathlib import Path
import pandas as pd,numpy as np

def profiles(x):
    meta=pd.read_csv(next(x.glob('GSE132040*metadata*gz')),index_col=0)
    tissues=meta['source name'].str.rsplit('_',n=1).str[0]
    keep=meta['characteristics: age'].isin(['3','6'])&tissues.map(tissues.value_counts()).gt(10)
    assert keep.sum()==197
    f=next(x.glob('GSE132040_19*gz'))
    with gzip.open(f,'rt') as reader:
        cols=reader.readline().strip().split(',')
    h=['gene']+[s for s in cols[1:] if s.split('.')[0] in meta.index[keep]]
    counts=pd.read_csv(f,index_col=0,usecols=h,na_filter=False)
    counts.columns=counts.columns.str.split('.').str[0]
    assert len(counts.T)==197
    cpm=1e6*counts/counts.sum()
    cpm=cpm[~cpm.index.duplicated(False)]
    return cpm.T.groupby(tissues.loc[cpm.columns]).median().T

def bins(x,ann):
    q=x+.5
    broad=(q.min(1)>=2)&(q.max(1)/q.min(1)<=10)
    z=q.idxmax(1)
    r=pd.Series(np.sort(q.values,axis=1)[:,-2],index=q.index)
    out=pd.DataFrame(index=q.index)
    out['top']=z
    out['fourfold']=np.where(q.max(1)>=4*r,z,'neither')
    out['broad']=broad
    out['pair']=np.select([q.Liver>=10*q.Limb_Muscle,q.Limb_Muscle>=10*q.Liver],['Liver','Limb_Muscle'],default='neither')
    sym=ann.symbol[~ann.symbol.duplicated(False)&ann.symbol.notna()]
    out=out.reindex(sym);out.index=sym.index
    out.index.name='gene'
    return out

