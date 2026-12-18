"""P65e. Check which parts of coding and untranslated segments the mouse tracks cover."""
from tracks import *
GENES={'Pln':'NM_023129','Atp2a1':'NM_007504','Atp2a2':'NM_009722','Sln':'NM_025540','Uchl1':'NM_011670'}


def loadref(d):
    a=pd.read_table(d/'mm9.gz',header=None).set_index(1)
    lookup={}
    for name,tx in GENES.items():
        r=a.loc[tx]
        assert r[12]==name
        bounds=lambda k:np.array(list(map(int,r[k].rstrip(',').split(','))))
        e=list(zip(bounds(9),bounds(10)))
        lookup[name]=[r[2],e,r[6],r[7]]
    return lookup


def small(blob,key,ref):
    with gzip.GzipFile(fileobj=io.BytesIO(blob)) as f:
        assert key in f.readline().decode()
        bed=pd.read_table(f,names=['chrom','a','b','h'],dtype={'chrom':'category','a':'int32','b':'int32','h':'float64'})
    cache={}
    for g,(chrom,ex,cds0,cds1) in ref.items():
        a,b=ex[0][0],ex[-1][1]
        v=bed.loc[(bed.chrom==chrom)&(bed.a<b)&(bed.b>a)]
        vec=np.zeros(b-a)
        for t in v.itertuples():vec[max(0,t.a-a):t.b-a]=t.h
        cache[g]=vec
    return cache


def extract(d,out,fetch):
    init(d,fetch)
    x,urls=data(d)
    ref=loadref(d)
    out.mkdir(exist_ok=True,parents=True)
    for i,(key,url) in enumerate(urls.items()):
        src=d/f'track{i}.gz'
        p=out/f'local{i}.npz'
        if not p.exists():
            if src.exists():blob=src.read_bytes()
            elif fetch:blob=get(url)
            else:raise FileNotFoundError(src)
            assert hashlib.sha256(blob).hexdigest()==HASH[i]
            c=small(blob,key,ref)
            np.savez_compressed(p,**c)
        print(i,key,flush=True)


if __name__=='__main__':extract(Path(sys.argv[1]),Path(sys.argv[2]),'--fetch' in sys.argv)
