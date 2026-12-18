"""L11e. Compare public aggregate KNIGHT files across two reports."""
import sys,csv,hashlib
from pathlib import Path
from denominators import load,grid
import pandas as pd
import numpy as np
from scipy import stats
import openpyxl

CHECK={
 'jci-135-190850-s234.xlsx':'21443c6be821032b5b6f92678d38145cb30b5d03c6f54691b15320e6da79ac78',
 'jci-135-190850-s235.xlsx':'c4c003bff8957890b81533483ef7234e950bb5313962b59c5efc8657653d6110',
 'insulin1.xlsx':'df4cf6259450e65f233fa1ebaba39df7bdec66f3b816197e1bbfecc841014fb9',
 'insulin2.xlsx':'bd3709dda39b3f7f0954531f52e19e1415a1d4777541d137bc6c32d4949da3c2',
 'insulin5.xlsx':'77c8baaf6240bf2cd480b82bd63f9c388dfe1751b959d3e13865c19a6d22d432',
 'insulin6.xlsx':'852a59b0837e245c3a328f18adbf1ec7c06e598e3879a6cc04def3574c6c6fa9'
}


def effects(path,tag):
    p=Path(path)/('jci-135-190850-s23'+str(tag+3)+'.xlsx')
    raw=openpyxl.load_workbook(p,read_only=True,data_only=True)
    data=list(raw.worksheets[0].values)
    # In two rows the quoted protein name was split across cells.
    items=[next(csv.reader([';'.join(str(x) for x in row if x is not None)]))for row in data]
    assert len(items)==7290 and set(map(len,items))=={10}
    df=pd.DataFrame(items[1:],columns=items[0]).set_index('AptName')
    assert df.index.is_unique
    return df


def compare(name,a,b,cols):
    if 'AptName' in a.columns:a=a.set_index('AptName')
    if 'AptName' in b.columns:b=b.set_index('AptName')
    assert a.index.is_unique and b.index.is_unique
    assert len(a)==len(b)==7289
    ids=a.index.intersection(b.index)
    print(name,'matching',len(ids))
    for col in cols:
        x,y=a.loc[ids,col].to_numpy(float),b.loc[ids,col].to_numpy(float)
        print(col,'within 1e-12',sum(abs(x-y)<1e-12),'max',np.max(abs(x-y)),'finite',np.isfinite(y).sum())
        if col=='adj.P.Val':print('below .05',sum(x<.05),sum(y<.05))


def run(path):
    p=Path(path)
    for name,h in CHECK.items():assert hashlib.sha256((p/name).read_bytes()).hexdigest()==h
    old=load(p/'jci-135-190850-s238.xlsx')
    new=pd.read_excel(p/'insulin5.xlsx',sheet_name=None)
    for k,d in zip(['estradiol','testosterone'],new.values()):
        compare(k,old[k],d,list(old[k].columns[1:3]))
    sig=set()
    for tag in [1,2]:
        a=effects(path,tag)
        sig|=set(a.index[a['adj.P.Val'].astype(float)<.05])
        b=pd.read_excel(p/('insulin'+str(tag)+'.xlsx'))
        compare(str(tag),a,b,['logFC','AveExpr','t','P.Value','adj.P.Val','B'])
    for k in ['mGFR','ERPF']:
        d=old[k]
        print(k,'DE union',len(sig),'also nominal',len(sig&set(d.loc[d['p.value']<.05,'AptName'])))
    u=pd.read_excel(p/'insulin6.xlsx')
    r,z=u.iloc[:,1].to_numpy(float),u.iloc[:,2].to_numpy(float)
    print('clamp finite pairs',np.isfinite(r+z).sum(),len(u))
    assert np.isfinite(r+z).all()
    ns=np.arange(3,100)
    scores=[np.max(abs(stats.t.sf(abs(r)*np.sqrt((n-2)/(1-r*r)),n-2)*2-z))for n in ns]
    n=int(ns[np.argmin(scores)])
    print('implied clamp n, max gap, tie loss, hits',n,min(scores),*grid(r,n))


if __name__=='__main__':run(*sys.argv[1:])
