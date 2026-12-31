"""Direct test of the MID1 prediction in a second public human study."""
from pathlib import Path
import sys,gzip,csv,tarfile,re,itertools
from collections import Counter
import numpy as np
import pandas as pd
from nuclei import checked,save
from ipsc_load import load,MID
from ipsc_counts import split

SERIES='GSE142612'
SYM='Homo_sapiens.GRCh38.96.chr.gtf.gz'
LINES='SBMA1E SBMA2E SBMA3E SBMA4E EKA TIGE9 YFE16 YFE19'.split()
SETS={'motor':'MNX1 ISL1 ISL2 CHAT SLC18A3 SLC5A7',
      'neuronal':'SNAP25 TUBB3 MAP2 ELAVL3 RBFOX3',
      'progenitor':'SOX2 PAX6 NES','reference':'RPLP0 TBP PPIA HPRT1 GUSB',
      'six':'ASIC2 FAM155A KCNIP4 CNTNAP2 NRXN3 GRIP1','peptide':'UTS2 CALCA CALCB VIP'}
SETS={k:v.split() for k,v in SETS.items()}
TEST=['MID1','AR']+sum(SETS.values(),[])

def second(folder,cache,out):
    with gzip.open(checked(folder,SERIES+'_series_matrix.txt.gz'),'rt') as f:
        meta=[r for r in csv.reader(f,delimiter='\t') if r and r[0].startswith('!Sample_')]
    def get(k,i=0):return [r[1:] for r in meta if r[0]=='!Sample_'+k][i]
    titles=get('title')
    assert titles==[n+'_'+s for s in ['NT','P4'] for n in LINES]
    geos=get('geo_accession')
    files=[n.split('/')[-1] for n in get('supplementary_file_1')]
    columns=[];qc=[]
    with tarfile.open(checked(folder,SERIES+'_RAW.tar')) as a:
        assert sorted(files)==sorted(item.name for item in a)
        for i,(sample,file,title) in enumerate(zip(geos,files,titles)):
            assert file.startswith(sample+'_') and file.endswith(title+'.txt.gz')
            assert (get('characteristics_ch1',1)[i]=='disease state: control')==(i%8>=4)
            t=pd.read_csv(a.extractfile(file),sep='\t',compression='gzip',dtype=str,keep_default_na=False)
            assert len(t)==58825 and t.columns[0]=='GeneSymbol' and t.columns[1].upper()==title
            if not i:labels=t.iloc[:,0].tolist()
            assert t.iloc[:,0].tolist()==labels
            v=t.iloc[:,1].to_numpy(dtype=float)
            assert (v>=0).all() and np.isfinite(v).all()
            columns.append(v)
            qc.append([v[v>0].min(),v.sum(),(v>0).sum()])
    freq=Counter(labels)
    eligible=[j for j,k in enumerate(labels) if freq[k]==1 and k and not k.isnumeric()]
    raw=pd.DataFrame(np.stack(columns,axis=1),index=labels)
    data=raw.iloc[eligible]
    assert data.index.is_unique and 'MID1' in data.index
    mapping={k:[] for k in TEST}
    with gzip.open(checked(folder,SYM),'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            r=line.split('\t')
            if r[2]!='gene':continue
            d=dict(re.findall(r'(\w+) "([^"]+)"',r[-1]))
            k=d.get('gene_name','')
            if k in mapping:mapping[k].append(d['gene_id'])
    assert mapping['MID1']==[MID]
    unit=np.asarray(qc)[:,0];counts=data.to_numpy()/unit
    rows=[]
    for g in TEST:
        v=data.loc[g].to_numpy() if g in data.index else None
        rows.append(dict(name=g,labels=freq[g],possible_ids='|'.join(mapping[g]),available=v is not None,
                        minimum=None if v is None else v.min(),positive=None if v is None else (v>0).sum(),
                        min_units=None if v is None else (v/unit).min()))
    save(out,'second_coverage',rows)
    data.to_csv(Path(cache)/'second.tsv.gz',sep='\t')
    return data

def units(mode,v):
    assert v.shape[-1]==8
    a=v[...,:4];b=v[...,4:]
    if mode=='labels':b=np.concatenate([b[...,:2],b[...,2:].mean(-1,keepdims=True)],axis=-1)
    elif mode=='clone1':b=b[...,[0,1,2]]
    elif mode=='clone2':b=b[...,[0,1,3]]
    elif mode=='without_EKA':b=np.concatenate([b[...,1:2],b[...,2:].mean(-1,keepdims=True)],axis=-1)
    else:assert mode=='eight_lines'
    return a,b

def compare(a,b):
    yr=a.mean();xr=b.mean()
    cases=(a.sum()-a)/(len(a)-1)
    ctrls=(b.sum()-b)/(len(b)-1)
    def ratio(a,b):return a/b if b>0 else np.nan
    full=np.r_[a,b]
    diff=[]
    for ix in itertools.combinations(range(len(full)),len(a)):
        z=np.isin(np.arange(len(full)),ix)
        diff.append(full[z].mean()-full[~z].mean())
    return dict(case_mean=yr,comparison_mean=xr,ratio=ratio(yr,xr),
        geo_plus_1=2**(np.log2(a+1).mean()-np.log2(b+1).mean()),
        case_n=len(a),control_n=len(b),higher=(a[:,None]>b).sum(),
        omit_case_min=ratio(cases.min(),xr),omit_case_max=ratio(cases.max(),xr),
        omit_control_min=ratio(yr,ctrls.max()),omit_control_max=ratio(yr,ctrls.min()),
        omit_both_min=ratio(cases.min(),ctrls.max()),omit_both_max=ratio(cases.max(),ctrls.min()),
        realloc_at_least=(np.array(diff)>=yr-xr-1e-10).sum(),realloc_total=len(diff))

def samples(data,out):
    v=data.loc['MID1'].to_numpy()
    z=data.loc[(data>=10).all(axis=1)].to_numpy()
    assert len(z)>1000
    fx=np.log2(z+1)
    center=np.median(fx-fx.mean(1,keepdims=True),axis=0)
    ref=np.log2(data.loc[SETS['reference']].to_numpy()+1)
    shift=np.median(ref-ref.mean(1,keepdims=True),axis=0)
    rows=[]
    for tag,level in [('submitted',v),('median_centered',(v+1)/2**center),('reference_centered',(v+1)/2**shift)]:
        p,q=level.reshape(2,8)
        for key,r in [('NT',p),('P4',q),('mean',(p+q)/2),('P4_over_NT',q/p)]:
            for mode in ('labels','eight_lines','clone1','clone2','without_EKA'):
                a,b=units(mode,r)
                rows.append(dict(method=tag,arm=key,grouping=mode,**compare(a,b)))
    save(out,'second_mid1',rows)
    for arm,z in [('NT',v[:8]),('P4',v[8:])]:
        print(arm,{k:round(x,4) for k,x in compare(*units('labels',z)).items()
                  if k in ['ratio','omit_case_min','omit_control_min','omit_both_min','omit_both_max','higher']})

def context(d,source,out,rows):
    for g in TEST:
        if g not in d.index:continue
        m=d.loc[g].to_numpy()
        if source=='GSE138053':
            a,b=split(m,'equal_labels')
            labels={'vehicle':(a[:,1],b[:,1]),'DHT':(a[:,0],b[:,0])}
        else:labels={'NT':units('labels',m[:8]),'P4':units('labels',m[8:])}
        for condition,(a,b) in labels.items():
            r=compare(a,b)
            rows.append(dict(series=source,key=g,condition=condition,level='gene',n=1,
                             **{k:r[k] for k in ('case_mean','comparison_mean','ratio','higher','geo_plus_1')}))
    for group,genes in SETS.items():
        keep=[g for g in genes if g in d.index]
        if not keep:continue
        ref=np.median(np.log2(1+d.loc[keep].to_numpy()),axis=0)
        mid=np.log2(1+d.loc['MID1'].to_numpy())
        for lab,val in [('marker',ref),('MID1_relative',mid-ref)]:
            if source=='GSE138053':
                a,b=split(val,'equal_labels')
                labels={'vehicle':(a[:,1],b[:,1]),'DHT':(a[:,0],b[:,0])}
            else:labels={'NT':units('labels',val[:8]),'P4':units('labels',val[8:])}
            for condition,(a,b) in labels.items():
                rows.append(dict(series=source,key=group,condition=condition,level=lab,n=len(keep),
                                 higher=(a[:,None]>b).sum(),geo_plus_1=2**(a.mean()-b.mean())))

def main(folder,cache,out):
    y=second(folder,cache,out)
    samples(y,out)
    t,x,_,_=load(cache)
    z=pd.DataFrame(x['tpm'],index=t.Name)
    z=z[~z.index.duplicated(keep=False)]
    rows=[]
    context(z,'GSE138053',out,rows)
    context(y,SERIES,out,rows)
    save(out,'second_panels',rows)
if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    main(*sys.argv[1:])
