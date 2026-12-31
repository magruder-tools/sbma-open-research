"""Read DAT image timestamps in public CEL records with two parsers, then audit design.
Times are naive header values. They are not collection times.
"""
from pathlib import Path
from collections import Counter
import csv,sys,datetime as dt,tarfile,gzip,re,io
from Bio.Affy import CelFile
import pandas as pd
import numpy as np
from array_signals import TAGS,matrix
from cord_array import groups,STAGE
from nuclei import checked,save

def read(folder):
    data,files=matrix(folder)
    headers=[];ids=[]
    with tarfile.open(checked(folder,'GSE39865_RAW.tar')) as a:
        for name,gsm,filename in zip(TAGS,data.columns,files[0]):
            assert filename.startswith(gsm+'_') and filename.endswith('.CEL.gz')
            with gzip.open(a.extractfile(filename)) as f:raw=f.read(8192)
            before,sep,_=raw.partition(b'[INTENSITY]')
            assert sep and before.startswith(b'[CEL]')
            literal=before.decode('latin1')
            line,=[v for v in literal.splitlines() if v.startswith('DatHeader=')]
            string,=re.findall(r'\b\d{2}/\d{2}/\d{2} \d{2}:\d{2}:\d{2}\b',line)
            stamp=dt.datetime.strptime(string,'%m/%d/%y %H:%M:%S')
            # Independent Biopython parser reads the original header up to the signal section.
            rec=CelFile.read(io.StringIO(literal))
            alt=rec.DatHeader
            assert rec.version==3 and rec.ncols==rec.nrows==1002
            assert alt['scan-date']+' '+alt['scan-time']==string
            assert filename==gsm+'_'+alt['filename']+'.CEL.gz'
            ids.append(alt['scanner-id'])
            condition=name[:3] if name[0]!='W' else name
            headers.append(dict(gsm=gsm,name=name,group=condition,file_stem=alt['filename'],
                header_date=stamp.date().isoformat(),header_time=stamp.time().isoformat()))
    assert len(set(ids))==1 and all(ids)
    tab=pd.DataFrame(headers)
    dates=sorted(tab.header_date.unique())
    assert dates==['2004-12-21','2005-01-06','2005-01-28']
    tab['day']=tab.header_date.map(dict(zip(dates,'ABC')))
    tab['order']=tab.header_time.groupby(tab.day).rank(method='first').astype(int)
    assert not tab.duplicated(['day','header_time']).any()
    return tab

def design(f):
    t=f.iloc[:18]
    assert t.name.tolist()==TAGS[:18]
    x=pd.concat([pd.get_dummies(t.group),pd.get_dummies(t.day,drop_first=True)],axis=1).astype(float)
    assert len(x.columns)==8 and np.linalg.matrix_rank(x)==8
    assert len(t[['day','group']].drop_duplicates())==8
    return x

def est(x,c):
    w=c @ np.linalg.pinv(x)
    if not np.allclose(w @ x,c,atol=1.e-10,rtol=1.e-10):return None
    w[abs(w)<1e-10]=0
    return w

def weights(f):
    x=design(f)
    full={}
    for tag,age in STAGE.items():
        p,q,w=groups(tag)
        raw=np.zeros(18);raw[p]=1/3;raw[q]=-1/3
        c=1.*(x.columns=='97'+tag)-1.*(x.columns=='24'+tag)
        adj=est(x.to_numpy(),c)
        ok=[j for j in 'ABC' if set(f.loc[f.day==j,'group']).issuperset({'24'+tag,'97'+tag})]
        assert len(ok)<=1
        same=None
        if ok:
            same=np.zeros(18)
            for gene,sgn in [('24',-1),('97',1)]:
                used=f.index[f.day.eq(ok[0])&f.group.eq(gene+tag)]
                same[used]=sgn/len(used)
            assert np.allclose(same,adj)
        full[age]=(raw,adj,same,c)
    assert np.allclose(full['7-9'][1],[-1/3]*3+[0]*3+[-.5,-.5,1,1]+[0]*8)
    return full

def audit(folder,out):
    f=read(folder)
    save(out,'scan_dates',f)
    print(pd.crosstab(f.group,f.day))
    x=design(f)
    wts=[];rows=[];drop=[]
    for age,(raw,adj,same,c) in weights(f).items():
        n=Counter(f.iloc[:18].group)
        for i,name in enumerate(TAGS[:18]):
            changed=est(x.drop(i).to_numpy(),c)
            wts.append(dict(age=age,chip=name,raw=raw[i],additive=adj[i],same_day=None if same is None else same[i],
                            estimable_without=changed is not None))
        for (lab,day),part in f.iloc[:18].groupby(['group','day']):
            y=x.drop(part.index)
            drop.append(dict(age=age,omitted_group=lab,omitted_day=day,n=len(part),
                     rank=np.linalg.matrix_rank(y),estimable=est(y.to_numpy(),c) is not None))
        rows.append(dict(age=age,rank=np.linalg.matrix_rank(x),transgenic_arrays=len(x),conditions=len(n),
            occupied=f.iloc[:18].groupby(['group','day']).ngroups,date_overlap=same is not None,
            raw_sq=raw @ raw,adjusted_sq=adj @ adj,relative_sd=np.linalg.norm(adj)/np.linalg.norm(raw),
            indispensable=' '.join(r['chip'] for r in wts if r['age']==age and not r['estimable_without'])))
    save(out,'scan_weights',wts)
    save(out,'scan_design',rows)
    save(out,'scan_omissions',drop)
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==3
    audit(*sys.argv[1:])
