"""L09 aggregate extraction. Reuse verified blocks, retain only selected new scores."""
import concurrent.futures as cf
import numpy as np
import pandas as pd
import requests,sys,hashlib,io,json
from pathlib import Path
from leads import Oxford,match,sources,names

class Reader(Oxford):
    def fetch(self,key,h,name):
        if not '/z/' in key or (self.cache/name).exists():
            return super().fetch(key,h,name)
        for trial in range(4):
            try:
                r=requests.get(self.base+key,timeout=(15,95))
                r.raise_for_status()
                raw=r.content
                assert hashlib.sha256(raw).hexdigest()==h
                return raw
            except Exception:
                if trial==3:raise


def prefetch(source,fields):
    def get(t):
        col,j=t
        return len(source.col(col,j))
    tasks=[(c,j)for j in range((source.nvar+65535)//65536) for c in fields]
    with cf.ThreadPoolExecutor(3) as pool:
        for k,n in enumerate(pool.map(get,tasks),1):
            assert n==65536
            if k%100==0 or k==len(tasks):print('index blocks',k,'/',len(tasks),flush=True)


def subset(a,tag,block,which,out):
    # Per-trait caches contain aggregate target-marker z values only.
    idx=which[which//1048576==block]
    name=a.t+'_'+tag+'_'+str(block)
    expected=a.manifest[f'traits/qd_ukb_{tag}/z/{block}']
    p=out/(name+'.npz')
    def sha(x,y):
        return hashlib.sha256(expected.encode()+x.astype('<i8').tobytes()+y.astype('<f4').tobytes()).hexdigest()
    if p.exists():
        with np.load(p,allow_pickle=False) as h:
            if np.array_equal(idx,h['idx']):
                y=h['z']
                assert sha(idx,y)==h['digest'].item()
                return tag,idx,y
    v=a.zscore(tag,block)[idx%1048576].copy()
    np.savez(p,idx=idx,z=v,digest=sha(idx,v))
    return tag,idx,v


def matrix(src,d,traits,out):
    ids=d.idx.to_numpy(dtype=int)
    blocks=sorted(set(ids//1048576))
    tasks=[(tag,j)for tag in traits for j in blocks]
    out.mkdir(exist_ok=True,parents=True)
    table=pd.DataFrame(index=ids,columns=traits,dtype=float)
    def attempt(task):
        tag,j=task
        try:return subset(src,tag,j,ids,out)
        except Exception as e:
            print('Failed',tag,j,str(e)[:180],flush=True)
            return None
    failed=[]
    with cf.ThreadPoolExecutor(3)as pool:
        for i,res in enumerate(pool.map(attempt,tasks),1):
            if res is None:
                failed.append(tasks[i-1])
                continue
            tag,idx,val=res
            table.loc[idx,tag]=val
            if i%13==0 or i==len(tasks):print('blocks done',i,'of',len(tasks),flush=True)
    if failed:raise RuntimeError(f'{len(failed)} failed. Retry to fill remaining blocks')
    assert table.index.is_unique
    return d.join(table,on='idx')


def run(which,folder,cache,sbma,dest):
    leads=sources(folder)
    source=Reader(which,cache)
    prefetch(source,['rs_id','a1','a2','pos','eaf'])
    d=match(source,leads)
    if which=='p':
        tags=names(sbma)
        priority=['eda2r','art3','rgma','cst3','fabp3','ttn','mstn']
        traits=priority+sorted(set(tags)-set(priority))
    else:
        traits=['Creatinine','Urea','Albumin']
    out=Path(dest)
    data=matrix(source,d,traits,out)
    print('N, missing/zero',len(data),int(data[traits].isna().sum().sum()),int((data[traits]==0).sum().sum()))
    data.to_csv(out/(which+'.csv'),index=False)


if __name__=='__main__':run(*sys.argv[1:])
