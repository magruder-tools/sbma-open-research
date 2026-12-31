"""Audit deposited GSE39865 signals and obtain alternative perfect-match intensities.
Archive contents are read in memory. The transforms include all 21 arrays.
"""
from pathlib import Path
from collections import defaultdict
import csv,sys,gzip,tarfile
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from chip_reader import parse,cel,coords,correction,quantiles
from platform_check import Q,DATA
from nuclei import save,checked

TAGS=[k+s+'-'+str(i) for k in ['24','97'] for s in 'PEA' for i in range(1,4)]+['WP','WE','WA']

def matrix(folder):
    meta=defaultdict(list)
    with gzip.open(checked(folder,Q+'_series_matrix.txt.gz'),'rt') as f:
        for s in f:
            if s.startswith('!series_matrix_table_begin'):break
            if s.startswith('!Sample_'):
                row=next(csv.reader([s],delimiter='\t'))
                meta[row[0][8:]].append(row[1:])
        x=pd.read_csv(f,sep='\t',index_col=0,comment='!')
    assert meta['description'][0]==TAGS
    assert meta['geo_accession'][0]==list(x.columns)==['GSM'+str(980511+i) for i in range(21)]
    assert x.index.is_unique and x.shape==(45101,21) and (x>0).all().all() and np.isfinite(x.to_numpy()).all()
    return x,[[s.rsplit('/',1)[-1] for s in col] for col in meta['supplementary_file']]

def submit(folder,cache,out,x,files,archive):
    a=x.to_numpy()
    tagged=[]
    for name,u,v in zip(x.columns,*files):
        assert u.startswith(name+'_') and v.startswith(name+'_')
        with gzip.open(archive.extractfile(v)) as f:
            stats=parse(f.read(),u.split('_',1)[1][:-3])
        tagged.append((stats[0],stats[2]))
    raw,call=[np.stack(k,axis=1) for k in zip(*tagged)]
    assert raw.min()>0
    scale=np.median(np.sort(a,axis=0)/np.sort(raw,axis=0),axis=0)
    scaled=raw*scale
    dist,ix=cKDTree(np.log(scaled[:,:6])).query(np.log(a[:,:6]),k=2)
    order=ix[:,0]
    assert len(set(order))==45101
    error=np.abs(scaled[order]/a-1)
    assert np.max(error)<1e-5
    ct=call[order]
    obs=[]
    for i,v in enumerate(TAGS):
        obs.append(dict(tag=v,gsm=x.columns[i],chp_scale=scale[i],maximum_relative_error=error[:,i].max(),
            present=(ct[:,i]==0).sum(),marginal=(ct[:,i]==1).sum(),absent=(ct[:,i]==2).sum()))
    save(out,'chip_audit',obs)
    np.savez_compressed(Path(cache)/'array.npz',probes=x.index.to_numpy(dtype=str),lf=np.log2(a),
                        tags=np.array(TAGS),present=ct==0)
    print('Recovered all',a.size,'signal values with max relative error',error.max(),flush=True)

def probe_data(folder,cache,out,x,files,archive):
    xy,sym=coords(checked(folder,DATA))
    assert set(sym)==set(x.index)
    A=[];adj=[];qc=[]
    for tag,t in zip(TAGS,files[0]):
        col=cel(archive,t,xy)
        a,(mu,sd,rate)=correction(col)
        A.append(col);adj.append(a)
        qc.append(dict(tag=tag,mu=mu,sd=sd,lambda_exp=rate,min_pm=col.min(),median_pm=np.median(col)))
        print('Read',tag,len(col),flush=True)
    save(out,'chip_background',qc)
    for scale,vals in [('uncorrected',A),('adjusted',adj)]:
        z=np.log2(quantiles(np.stack(vals,axis=1),slice(None)))
        assert np.isfinite(z).all()
        np.save(Path(cache)/('chip_'+scale+'.npy'),z.astype(np.float32),allow_pickle=False)

def run(folder,cache,out):
    x,files=matrix(folder)
    with tarfile.open(checked(folder,'GSE39865_RAW.tar')) as ar:
        assert sorted(sum(files,[]))==sorted(w.name for w in ar)
        submit(folder,cache,out,x,files,ar)
        probe_data(folder,cache,out,x,files,ar)

if __name__=='__main__':
    assert __debug__ and len(sys.argv)==4
    run(*sys.argv[1:])
