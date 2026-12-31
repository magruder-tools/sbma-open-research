"""Test unique transcript labels against the historical mouse reference and BR001762.1.
No genome, per-read records, oligonucleotides, or raw sequences are redistributed.
A local cache of word-count summaries permits reuse without a second 806 MB transfer.
"""
from pathlib import Path
import collections,gzip,sys,io,hashlib,time,subprocess,tempfile
import requests
import numpy as np
import pandas as pd
import word_check
from strand_select import inputs
from marker_reads import records,K,rev
from source import save,checked

FILE='Mus_musculus.GRCm38.dna.primary_assembly.fa.gz'
URL='https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/dna/'+FILE
SIZE=805984352
HERE=Path(__file__).resolve().parent
NAMES=['Mid1','Erdr1','G530011O06Rik','Gm15726','Gm15247','Mid1-ps1','Gm47283']
def public_bytes(file=None):
    if file is not None:
        f=Path(file)
        assert f.name==FILE and f.stat().st_size==SIZE
        with f.open('rb') as stream:
            while True:
                data=stream.read(8<<20)
                if not data:return
                yield data
        return
    with requests.Session() as session:
        step=8<<20
        prev=None
        for i in range(0,SIZE,step):
            j=min(i+step,SIZE)
            for attempt in range(5):
                try:
                    with session.get(URL,headers={'Range':f'bytes={i}-{j-1}','Accept-Encoding':'identity'},
                                     timeout=(18,120),stream=True) as x:
                        x.raise_for_status()
                        assert x.status_code==206 and x.headers['Content-Range']==f'bytes {i}-{j-1}/{SIZE}'
                        tag=x.headers.get('ETag')
                        if prev is not None:assert prev==tag
                        prev=tag
                        data=x.content
                        if len(data)!=j-i:raise IOError('short range')
                    break
                except (requests.RequestException,IOError):
                    if attempt==4:raise
                    time.sleep(1+2*attempt)
            yield data

class Source(io.RawIOBase):
    def __init__(self,file=None):
        self.x=public_bytes(file);self.hash=hashlib.sha256();self.fetched=0
        self.remain=b''
        self.test=subprocess.Popen(['sum','-r'],stdin=subprocess.PIPE,stdout=subprocess.PIPE)
    def readable(self):return True
    def readinto(self,b):
        if not self.remain:
            data=next(self.x,None)
            if data is None:return 0
            self.hash.update(data)
            self.test.stdin.write(data)
            self.remain=memoryview(data)
            self.fetched+=len(data)
        n=min(len(b),len(self.remain))
        b[:n]=self.remain[:n];self.remain=self.remain[n:]
        return n
    def digest(self):
        self.test.stdin.close()
        p=self.test.stdout.read().decode().strip().split()
        assert self.test.wait()==0 and p[:2]==['20889','787095'],p
        assert self.fetched==SIZE
        return self.hash.hexdigest()

def chunks(f):
    """Return complete chromosomal pieces with zero-based start on each FASTA contig."""
    name=None
    begin=0;tail=b''
    while True:
        raw=f.read(2<<20)
        s=tail+raw
        if not raw and not tail:break
        if raw:
            s,_,tail=s.rpartition(b'\n')
            assert len(tail)<1024
        else:tail=b''
        parts=s.split(b'>')
        for j,p in enumerate(parts):
            if j:
                title,_,p=p.partition(b'\n')
                name=title.split()[0].decode()
                begin=0
            u=p.replace(b'\n',b'').replace(b'\r',b'').upper()
            if not u:continue
            assert name is not None and not set(u)-set(b'ACGTN')
            yield name,begin,u
            begin+=len(u)

def words(glia,ind):
    v=collections.defaultdict(set)
    for gid,g,_,s in records(inputs(glia,ind)):
        if g not in NAMES:continue
        for i in range(len(s)-K+1):
            w=s[i:i+K]
            if 'N' in w or len(set(w))<3:continue
            v[min(w,rev(w))].add(g)
    names=sorted(v)
    h=hashlib.sha256(''.join(names).encode('ascii')).hexdigest()
    assert sum('Mid1' in k for k in v.values())==6687
    finder=word_check.Automaton()
    for i,w in enumerate(names):
        finder.add_word(w,i)
        finder.add_word(rev(w),i)
    return names,v,h,finder

def measure(stream,m,n,regional=False):
    # Three historical groups are the Mid1 neighborhood, remainder of X,
    # and all other sequence split into Y vs the rest.
    tally=np.zeros((n,5),np.int64)
    seen=collections.Counter()
    hits=collections.Counter()
    positions=np.full((n,2),-1,np.int64)
    tail=b'';last=None
    for name,start,seq in chunks(stream):
        if name!=last:
            assert name not in seen and start==0
            if last:print(last,seen[last],hits[last],flush=True)
            tail=b'';last=name
        assert seen[name]==start
        seen[name]+=len(seq)
        data=tail+seq
        for j,i in m.iter(data.decode('ascii')):
            # First aligned base, one-based.
            pos=start-len(tail)+j+2-K
            assert pos>=1
            if regional:
                col=0 if pos<=114682 else 1
            elif name=='X':col=0 if 169685199<=pos<=170020000 else 1
            elif name=='Y':col=2 if pos>=90745845 else 3
            else:col=4
            tally[i,col]+=1
            if col==0:
                if positions[i,0]<0:positions[i,0]=pos
                positions[i,1]=pos
            hits[name]+=1
        tail=data[1-K:]
    assert tally.sum()==sum(hits.values())
    return tally,positions,[dict(contig=k,bases=s,occurrences=hits[k]) for k,s in seen.items()]

def public_check(digest):
    p=HERE/'results'/'genome_source.csv'
    if p.exists():
        pinned=pd.read_csv(p).iloc[0]
        assert digest==pinned.sha256 and int(pinned['bytes'])==SIZE and pinned.url==URL

def run(glia,ind,work,out,file=None):
    root=Path(work);root.mkdir(parents=True,exist_ok=True)
    names,targets,h,m=words(glia,ind)
    print('reference indices',len(names),h,flush=True)
    f=checked(ind,'BR001762.fa')
    with f.open('rb') as src:
        local,rpos,summary=measure(src,m,len(names),True)
    assert len(summary)==1 and summary[0]['bases']==700018
    with Source(file) as b:
        with gzip.GzipFile(fileobj=io.BufferedReader(b,buffer_size=1<<20)) as stream:
            counts,pos,tab=measure(stream,m,len(names))
        raw=b.digest()
    public_check(raw)
    assert set([str(i) for i in range(1,20)]+['X','Y','MT'])<set(r['contig'] for r in tab)
    assert sum(r['bases'] for r in tab)>2.6e9
    np.savez_compressed(root/'word_counts.npz',ref=counts,br=local,x_bounds=pos,br_bounds=rpos,wordsha=h,dna=raw)
    save(out,'genome_contigs',tab)
    save(out,'genome_source',[dict(file=FILE,url=URL,sha256=raw,bytes=SIZE,bsd_sum=20889,bsd_blocks=787095,
              indices=len(names),index_sha256=h,total_bases=sum(x['bases'] for x in tab))])
    rows=[]
    for g in NAMES:
        j=np.array([g in targets[w] for w in names])
        a=counts[j].sum(1);b=local[j].sum(1)
        rows.append(dict(gene=g,exact_words=j.sum(),historical_once=(a==1).sum(),historical_absent=(a==0).sum(),
           historical_many=(a>1).sum(),historical_XY=((counts[j,:2].sum(1)>0)&(counts[j,2:4].sum(1)>0)).sum(),
           historical_outside_XY=(counts[j,4]>0).sum(),max_old=a.max(),br_present=(b>0).sum(),br_once=(b==1).sum(),
           br_many=(b>1).sum(),max_br=b.max(),old_once_br_many=((a==1)&(b>1)).sum()))
    save(out,'genome_words',rows)
    print(raw,flush=True)

if __name__=='__main__':run(*sys.argv[1:])
