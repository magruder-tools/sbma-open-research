"""Read selected Oxford Quickdraws public summary statistics, verify official SHA-256s."""
import sys,json,hashlib,concurrent.futures as cf
from pathlib import Path
import requests,openpyxl,numcodecs
import numpy as np

SOURCE='https://www.stats.ox.ac.uk/publication-data/sge/ppg/quickdraws/'
MANIFEST={'p':'f09cf64fdcf1cbe6ab03f3e2e217d0b7dc0ad238fd346db6c24ca48e07425f7f',
          'b':'0b031724d47bc0a4e1ff61e6d0e098873b6fd87315bb7232212b1c73855b40bd'}
TARGETS=['rs36060036','rs78378222']


def datahash(buf):return hashlib.sha256(buf).hexdigest()


class Oxford:
    def __init__(self,t,cache):
        self.base=SOURCE+{'p':'plasma_protein','b':'blood'}[t]+'/sumstore/'
        self.cache=Path(cache)
        self.t=t
        self.cache.mkdir(parents=True,exist_ok=True)
        manifest=self.fetch('MANIFEST.sha256',MANIFEST[t],t+'sha')
        self.manifest={k.removeprefix('exact.zarr/'):v for v,k in (s.split(maxsplit=1) for s in manifest.decode().splitlines()) if k.startswith('exact.zarr/')}
        self.m=json.loads(self.read('.zmetadata',t+'meta'))['metadata']
        assert self.m['.zattrs']['version']==1
        self.chr=self.chunk('variants/chrom',0,t+'chrom')
        assert self.chr.min()==0 and self.chr.max()==21
        assert self.m['.zattrs']['chrom_names']==list(map(str,range(1,23)))
        self.nvar=self.m['.zattrs']['n_variants']
        assert self.chr.size==self.nvar and np.all(self.chr[1:]>=self.chr[:-1])

    def fetch(self,key,h,name):
        dest=self.cache/name
        if dest.exists():
            raw=dest.read_bytes()
            assert datahash(raw)==h
            return raw
        for i in range(4):
            try:
                r=requests.get(self.base+key,timeout=(15,90))
                r.raise_for_status()
                raw=r.content
                assert datahash(raw)==h
                dest.write_bytes(raw)
                return raw
            except Exception:
                if i==3:raise

    def read(self,key,name):
        return self.fetch('exact.zarr/'+key,self.manifest[key],name)

    def chunk(self,path,j,name=None):
        meta=self.m[path+'/.zarray']
        key=path+'/'+str(j)
        raw=self.read(key,name or self.t+'_'+key.replace('/','_'))
        assert meta['compressor']['id'] in ('zstd','blosc')
        buf=numcodecs.get_codec(meta['compressor']).decode(raw)
        if meta['dtype']=='|O':
            assert meta['filters']==[{'id':'vlen-utf8'}]
            y=numcodecs.VLenUTF8().decode(buf)
        else:
            y=np.frombuffer(buf,dtype=meta['dtype'])
        assert len(y)==meta['chunks'][0]
        return y

    def col(self,col,j):return self.chunk('variants/'+col,j)

    def markers(self):
        # Locate by rsID with no assumed build.
        out={}
        for ch,rs in zip([16,17],TARGETS):
            a,b=np.flatnonzero(self.chr==ch-1)[[0,-1]]
            for j in range(a//65536,b//65536+1):
                ri=self.col('rs_id',j)
                for z in np.flatnonzero(ri==rs):
                    i=j*65536+int(z)
                    assert rs not in out and self.chr[i]+1==ch
                    info={k:self.col(k,j)[z] for k in ['a1','a2','eaf','pos','variant_id','se_unit']}
                    out[rs]=(i,info)
        assert set(out)==set(TARGETS)
        return out

    def zscore(self,trait,chunk):
        key='traits/qd_ukb_'+trait
        m=self.m[key+'/.zattrs']
        assert m['codec']=='float32' and m['source']['swapped']==0
        assert self.m[key+'/z/.zarray']['chunks']==[1048576]
        return self.chunk(key+'/z',chunk)


def names(file):
    tab=openpyxl.load_workbook(file,read_only=True,data_only=True)['Fig4']
    selected=sorted({r[0].lower() for r in tab.values if r[1]=='NIH'})
    assert len(selected)==40 and 'eda2r' in selected
    return selected


def run(cache,file):
    for t,traits in [('b',['Creatinine']),('p',names(file)+['cst3'])]:
        a=Oxford(t,cache)
        ix=a.markers()
        print(t,ix,flush=True)
        chunks=sorted(set(i//1048576 for i,info in ix.values()))
        tasks=[(k,j)for k in traits for j in chunks]
        def task(item):
            k,j=item
            z=a.zscore(k,j)
            return k,j,[(rs,float(z[i%1048576])) for rs,(i,h) in ix.items() if i//1048576==j]
        with cf.ThreadPoolExecutor(3)as pool:
            for k,j,v in pool.map(task,tasks):
                print(k,j,v,flush=True)


if __name__=='__main__':run(*sys.argv[1:])
