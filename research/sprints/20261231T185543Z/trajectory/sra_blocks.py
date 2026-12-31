"""Read a fixed subset of public GSE261519 and GSE286003 mouse spinal cord archives.
Default HTTP mode uses sparse temporary files. Consecutive pair numbers, SRA checks,
reference uniqueness, two thresholds and replication with complete files are advised.
SRA Toolkit 3.2.1, requests 2.x. The temporary file is never used for other columns.
"""
from pathlib import Path
import tempfile,subprocess,sys,struct,os,csv,shlex,re,hashlib,time
import numpy as np
import requests
HERE=Path(__file__).resolve().parent
NUM=100000
Q=5000
SIZE=1024**2
def check_runs():
    z=list(csv.DictReader((HERE/'results'/'cord_runs.csv').open()))
    assert len(z)==len({r['run'] for r in z})==42
    assert {r['series'] for r in z}=={'GSE261519','GSE286003'}
    assert all(re.fullmatch('SRR[0-9]{8}',r['run']) and int(r['bases_per_pair'])==202 for r in z)
    return {r['run']:r for r in z}

class File:
    def __init__(self,run,folder):
        r=check_runs()[run]
        self.n=int(r['paired_fragments'])
        self.windows=[(i,i+NUM-1) for i in [1,self.n//2+1,self.n-NUM+1]]
        self.path=(Path(folder)/(run+'.sra')).resolve()
        self.run=run
        self.url='https://sra-pub-run-odp.s3.amazonaws.com/sra/'+run+'/'+run
        self.ranges=[]
        self.etag=None
    def get(self,start,end):
        # End excluded. Reject a server that ignores the range or switches object versions.
        assert 0<=start<end and end-start<=10*SIZE
        for i in range(4):
            try:
                h={'Range':'bytes=%d-%d'%(start,end-1),'Accept-Encoding':'identity'}
                with requests.get(self.url,headers=h,stream=True,timeout=(18,90)) as x:
                    x.raise_for_status()
                    assert x.status_code==206
                    k=x.headers['Content-Range']
                    n=int(k.split('/')[-1])
                    assert k=='bytes %d-%d/%d'%(start,end-1,n) and n>end-1
                    etag=x.headers['ETag'].strip('"')
                    assert self.etag is None or (self.etag==etag and self.size==n)
                    self.etag=etag;self.size=n
                    a=x.content
                    assert len(a)==end-start
                break
            except requests.RequestException:
                if i==3:raise
                time.sleep(1+2*i)
        if not self.ranges:
            assert start==0 and a[:8]==b'NCBI.sra'
            self.off=struct.unpack_from('<Q',a,16)[0]
            assert self.off<len(a) and self.off>=24
            with self.path.open('xb') as f:f.truncate(n)
        with self.path.open('r+b') as f:f.seek(start);f.write(a)
        self.ranges.append(dict(run=self.run,object_bytes=self.size,etag=self.etag,
                              start=start,stop_exclusive=end,sha256=hashlib.sha256(a).hexdigest()))
    def listing(self):
        kar=shlex.split(os.environ.get('SRA_KAR','kar'))
        r=subprocess.run(kar+['-t',str(self.path),'--long-list'],capture_output=True,check=True,text=True,timeout=35)
        out={}
        for l in r.stdout.splitlines():
            v=l.split()
            if len(v)==6 and v[1].isdigit() and v[2].isdigit():
                left=self.off+int(v[2]);right=left+int(v[1])
                assert right<=self.size
                out[v[-1]]=left,right
        return out
    def getpart(self,start,end):
        for i in range(start,end,7*SIZE):
            self.get(i,min(i+7*SIZE,end))
    def prepare(self):
        self.get(0,512*1024)
        t=self.listing()
        col='tbl/SEQUENCE/col/'
        for path,(a,b) in t.items():
            if path.endswith('/data') and not path.endswith('/ALTREAD/data'):continue
            if b>512*1024:self.getpart(max(a,512*1024),b)
        a,b=t[col+'READ/data']
        assert 45<(b-a)/self.n<55
        for x,y in self.windows:
            pad=6*SIZE if 1<x and y<self.n else 2*SIZE
            lo=max(a,a+int((x-1)*(b-a)/self.n)-pad)
            hi=min(b,a+int(y*(b-a)/self.n)+pad)
            self.getpart(lo,hi)
            # Probe both boundaries, requesting more bytes if the compression rate varies.
            for grow in (5,10,20,0):
                try:
                    vs=list(self.records('READ',[(x,x),(y,y)]))
                    if len(vs)==2 and all(len(v)==202 for v in vs):break
                except (ValueError,AssertionError):
                    pass
                if not grow:raise IOError('SRA window needs a full download')
                left=max(a,lo-grow*SIZE)
                right=min(b,hi+grow*SIZE)
                self.getpart(left,lo);self.getpart(hi,right)
                lo,hi=left,right
        qk=next(k for k in (col+'ORIGINAL_QUALITY/data',col+'QUALITY/data') if k in t)
        a,b=t[qk]
        self.getpart(a,min(b,a+2*SIZE))
    def records(self,col,windows):
        vdb=shlex.split(os.environ.get('SRA_VDB','vdb-dump'))
        rng=','.join('%d-%d'%k for k in windows)
        arg=vdb+[str(self.path),'-T','SEQUENCE','-R',rng,'-C','READ_LEN,'+col,'-f','tab','-I']
        with tempfile.TemporaryFile() as errfile,subprocess.Popen(arg,stdout=subprocess.PIPE,stderr=errfile,bufsize=1024*512) as p:
            try:
                for i,j in windows:
                    for rid in range(i,j+1):
                        v=p.stdout.readline()
                        if not v:
                            errfile.seek(0)
                            e=errfile.read(2000)
                            raise ValueError((self.run,col,rid,e.decode(errors='replace')[:240]))
                        idx,n,s=v.rstrip(b'\r\n').split(b'\t')
                        assert int(idx)==rid and n.replace(b' ',b'')==b'101,101'
                        if col=='READ':assert len(s)==202
                        yield s
                assert not p.stdout.readline()
                errfile.seek(0)
                err=errfile.read(300)
                assert p.wait(timeout=60)==0 and not err,(self.run,col,err[:256])
            finally:
                if p.poll() is None:p.kill()
    def quality(self):
        v=np.stack([np.fromstring(s,dtype=np.uint8,sep=',') for s in self.records('QUALITY',[(1,Q)])])
        assert v.shape==(Q,202) and v.max()<=93
        q=dict(quality_pairs=Q)
        for j,b in enumerate(np.split(v,2,axis=1)):
            q.update({f'r{j+1}_'+k:f for k,f in dict(mean_q=b.mean(),q30=(b>=30).mean(),last10_q=b[:,-10:].mean()).items()})
        return q
    def each(self):
        yield from self.records('READ',self.windows)
if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        f=File('SRR31912966',tmp);f.prepare()
        print(f.run,len(f.ranges),sum(r['stop_exclusive']-r['start'] for r in f.ranges),f.quality())
        n=0
        for s in f.each():
            assert len(s)==202
            n+=1
        assert n==3*NUM
        print(n,'consecutive pairs across the three declared blocks')
