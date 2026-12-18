"""P65j. Retrieve the Clcn1 neighborhood from public recount3 mouse BigWigs.
Use the BigWig index to fill a short-lived sparse local file before calling pyBigWig.
Every retrieved coverage vector must reproduce the independent exon-sum file.
"""
from channel import *
from body import COLS
from concurrent.futures import ThreadPoolExecutor,as_completed
import requests,struct,tempfile,zlib,hashlib,time
import pyBigWig
LO=42291500 # zero-based
HI=42299325 # exclusive
BASE='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/base_sums/'


def url(study,run):
    assert study in SEP and run.startswith('SRR') and run[3:].isdigit()
    return BASE+f'{study[-2:]}/{study}/{run[-2:]}/sra.base_sums.{study}_{run}.ALL.bw'


def sparse(f,site):
    # Only little endian files with one chromosome dictionary leaf are needed.
    # Offsets follow the UCSC BigWig spec.
    size=tag=None
    with requests.Session() as r:
        def get(a,n):
            nonlocal size,tag
            b=a+n-1 if size is None else min(a+n,size)-1
            with r.get(site,headers={'Range':f'bytes={a}-{b}','Accept-Encoding':'identity'},stream=True,timeout=35) as q:
                if q.status_code!=206:raise ValueError(q.status_code)
                n0=int(q.headers['Content-Range'].split('/')[-1])
                assert q.headers['Content-Range']==f'bytes {a}-{b}/{n0}'
                if size is None:
                    size=n0;tag=q.headers['ETag']
                    f.truncate(size)
                assert tag==q.headers['ETag'] and size==n0
                x=q.content
                assert len(x)==b-a+1
                f.seek(a);f.write(x)
                return x
        h=get(0,32768)
        magic,ver,_,tree,dat,ind=struct.unpack_from('<IHHQQQ',h,0)
        assert magic==0x888ffc26 and ver==4
        code,block,key,val,n,_=struct.unpack_from('<IIIIQQ',h,tree)
        assert code==0x78ca8c91 and val==8
        leaf,_,count=struct.unpack_from('<BBH',h,tree+32)
        assert leaf and count==n
        chrom={}
        for i in range(n):
            name,idx,width=struct.unpack_from(f'<{key}sII',h,tree+36+i*(key+8))
            chrom[name.rstrip(b'\0').decode()]=idx
        target=chrom['chr6']
        root=get(ind,16384)
        code,bs=struct.unpack_from('<II',root)
        assert code==0x2468ace0 and bs<=1024
        blocks=[]
        def visit(blob):
            leaf,_,m=struct.unpack_from('<BBH',blob)
            assert m<=bs
            for i in range(m):
                pos=4+i*(32 if leaf else 24)
                x,y,u,v,offset=struct.unpack_from('<IIIIQ',blob,pos)
                if (x,y)>=(target,HI) or (u,v)<=(target,LO):continue
                if leaf:
                    n=struct.unpack_from('<Q',blob,pos+24)[0]
                    blocks.append((offset,n))
                else:visit(get(offset,4+32*bs))
        visit(root[48:])
        assert blocks
        a=min(t for t,n in blocks)
        b=max(t+n for t,n in blocks)
        assert b-a<4*1024**2
        x=get(a,b-a)
        for z,n in blocks:assert zlib.decompress(x[z-a:z-a+n])
        f.flush()
        return tag.strip('"'),size


def check(f,site):
    tag,size=sparse(f,site)
    with pyBigWig.open(f.name) as b:
        assert b.isBigWig()
        vals=b.values('chr6',LO,HI,numpy=True)
    x=np.nan_to_num(vals,nan=0.)
    assert x.min()>=0 and len(x)==HI-LO and np.array_equal(x,x.astype(int))
    return tag,size,x.astype('<i8')


def sums(d,s):
    want={f'chr6|{a}|{b}|+':k for k,(a,b) in COLS.items()}
    obs={}
    with gzip.open(d/f'sra.exon_sums.{s}.M023.gz','rt') as h:
        for line in h:
            if line.startswith('chromosome|'):idx=line.strip().split('\t')[1:]
            if not line.startswith('chr6|4229'):continue
            key,data=line.strip().split('\t',1)
            if key in want:
                obs[want[key]]=np.fromstring(data,sep='\t',dtype=np.int64)
    return pd.DataFrame(obs,index=idx)


def fetch(d,c,p,live,manifest=None):
    p.mkdir(parents=True,exist_ok=True)
    jobs=[]
    for s in SEP:
        md,gs=prior(c,s)
        ex=sums(d,s)
        for run in md.index:
            jobs.append((s,run,ex.loc[run].to_dict()))
    def get(item):
        s,run,totals=item
        site=url(s,run)
        path=p/(run+'.npz')
        if path.exists():
            with np.load(path,allow_pickle=False) as f:
                v,tag,n=f['coverage'],str(f['tag']),int(f['size'])
        else:
            assert live
            with tempfile.NamedTemporaryFile(dir=p) as f:
                tag,n,v=check(f,site)
        assert v.dtype==np.dtype('<i8') and len(v)==HI-LO
        for k,(a,b) in COLS.items():
            assert v[a-1-LO:b-LO].sum()==totals[k],(run,k,v[a-1-LO:b-LO].sum(),totals[k])
        row=[s,run,n,tag,hashlib.sha256(v.tobytes()).hexdigest()]
        if manifest is not None:assert manifest[run]==row
        if not path.exists():np.savez_compressed(path,coverage=v,tag=tag,size=n)
        return row
    out=[]
    if '--pilot' in sys.argv:jobs=jobs[:2]+jobs[-2:]
    for turn in range(5):
        if turn:time.sleep(2**turn)
        keep=[]
        with ThreadPoolExecutor(3) as pool:
            queue={pool.submit(get,j):j for j in jobs}
            for q in as_completed(queue):
                try:
                    x=q.result();out.append(x)
                    if len(out)%10==0:print(len(out),flush=True)
                except (requests.RequestException,ValueError) as e:
                    print(queue[q][1],repr(e)[:120],flush=True);keep.append(queue[q])
        jobs=keep
        if not keep:break
    assert not keep,len(keep)
    return pd.DataFrame(sorted(out),columns='study run size etag sha256'.split())


if __name__=='__main__':
    d,c,p=map(Path,sys.argv[1:4])
    sources(d,False)
    fetch(d,c,p,'--fetch' in sys.argv).to_csv(p/'tracks.csv',index=False)
