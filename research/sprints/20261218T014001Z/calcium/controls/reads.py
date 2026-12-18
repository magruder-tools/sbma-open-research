"""P63n. Independent screen of public BGISEQ mouse read prefixes.
Use only exact pieces common to both reference cDNAs and check prefix provenance.
"""
from tracks import init,data,Path,sys,re,pd,np,requests,hashlib,gzip,time,io
from concurrent.futures import ThreadPoolExecutor
from collections import Counter,defaultdict
import ahocorasick
FILES={
  "p63ena.tsv": [
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1065865&result=read_run&fields=run_accession,experiment_accession,sample_accession,sample_title,experiment_title,library_name,library_strategy,library_source,library_selection,library_layout,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,sra_ftp,submitted_ftp&format=tsv",
    "495a4d346f795e151863f74fcdfa718048bf3ec4668ca52a77b8598f82398160"
  ],
  "Mus_musculus.GRCm38.cdna.all.fa.gz": [
    "https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/cdna/Mus_musculus.GRCm38.cdna.all.fa.gz",
    "2947b18c23ca387ca5509a298c8feaa09b719c0110852851892e973da60ff655"
  ],
  "Mus_musculus_balbcj.BALB_cJ_v1.cdna.all.fa.gz": [
    "https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus_balbcj/cdna/Mus_musculus_balbcj.BALB_cJ_v1.cdna.all.fa.gz",
    "e9bad023e02d393fbb45cf2a80eaaad1a4b831d6911e833d71feccc872dec2b1"
  ]
}
MIB=1024**2
PARTS=3
LIMIT=400000
SRC=['Uchl1','Uchl1os','Ankrd1','Chrng','Myog','Atp2a1','Atp2a2','Sln','Eda2r','Gapdh','Myh7','Tnni1','Tnnc1','Pln','Aldh3a1','Scn5a','Hprt','Acta1','Ckm','Myh4','Myh6','Gadd45a','Cd68','Fap']
SHA={
    'SRR27598291':'9f5e49ec87cd57c9384a7631757e3faf0807bada4ead592bd76b1bc9375c7cdc',
    'SRR27598292':'c8b52469948a093e79e3fc9f93129a34a9630a93a112488390cfb4d37b4d00a6',
    'SRR27598293':'1cc4311b963bbaa021e3639099beaea33e1a690ba57727514226e3fd543d9da9',
    'SRR27598294':'2f1e26395c5131c3088def1a9944590d23421e06664bb02ce1e57dff652d120d',
    'SRR27598295':'d3198a42e00810c59d24a01a01767058ddf762175143c36b8f89bd2ec9e5da8a',
    'SRR27598296':'bfaa68827a1720260265f85fb9223e35eb21af54985a1f33aeca4f3aae0bdc81',
    'SRR27598297':'cce7fc279d251fdbf0867a313731f42a7b8a805f7582094800baed0eb5e8ecde',
    'SRR27598298':'9d60f26f1726dbfb509ce4e3ba518bb3456a2b2792c45ad3790d102709ed82ee',
    'SRR27598299':'6868aba5220f28ef44001943d1977a82ab4665d4e1947a6d6c4c25fa583c5750',
    'SRR27598300':'9d2be5f4d819e8bc58963cc3c17c7c10e02c392e6566fe3b32692f5d1d07fc6c',
    'SRR27598301':'6ed9a12237078ba469cbd4a7a03be069a3692f0485557be44e15d16287e66c23',
    'SRR27598302':'91551e5cf2aae8d8a466b4763c0050835778605bcb20f0e2846879d34290c52d',
}


def report(d,fetch):
    init(d,fetch,False)
    for f,(u,h) in FILES.items():
        p=d/f
        if not p.exists() and fetch:
            r=requests.get(u,timeout=120)
            r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==h
            p.write_bytes(r.content)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    m=pd.read_table(d/'p63ena.tsv').sort_values('library_name').reset_index(drop=True)
    meta=(d/'GSE253469.txt').read_text()
    assert list(m.library_name)==re.findall(r'^\^SAMPLE = (GSM\d+)',meta,re.M)
    assert list(m.experiment_accession)==re.findall(r'!Sample_relation = SRA: .*term=(SRX\d+)',meta)
    assert list(m.sample_title)==re.findall(r'!Sample_title = (.*)',meta)
    assert len(m)==m.run_accession.nunique()==12
    assert set(m.run_accession)==set(SHA)
    assert (m.read_count*50==m.base_count).all() and set(m.library_layout)=={'SINGLE'}
    assert set(m.instrument_model)=={'BGISEQ-500'}
    m['arm']=['CL']*3+['CR']*3+['BL']*3+['BR']*3
    return m


def chunk(url,begin,end,size):
    for tries in range(6):
        try:
            with requests.get(url,headers={'Accept-Encoding':'identity','Range':f'bytes={begin}-{end-1}'},timeout=120,stream=True) as r:
                assert r.status_code==206,(url,r.status_code)
                assert r.headers['Content-Range']==f'bytes {begin}-{end-1}/{size}'
                blob=r.content
                assert len(blob)==end-begin
                return blob
        except (requests.RequestException,AssertionError):
            if tries==5:raise
            time.sleep(2**tries)


def getprefix(d,m,fetch):
    def one(row):
        run=row.run_accession
        p=d/(run+'.prefix.gz')
        if fetch and not p.exists():
            url='https://'+row.fastq_ftp
            assert url.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/') and url.endswith('/'+run+'.fastq.gz')
            parts=[]
            for k in range(PARTS):
                piece=d/f'{run}.part{k}'
                if not piece.is_file():
                    piece.write_bytes(chunk(url,k*8*MIB,(k+1)*8*MIB,row.fastq_bytes))
                parts.append(piece.read_bytes())
            z=b''.join(parts)
            assert hashlib.sha256(z).hexdigest()==SHA[run]
            p.write_bytes(z)
        blob=p.read_bytes()
        assert len(blob)==PARTS*8*MIB
        h=hashlib.sha256(blob).hexdigest()
        assert h==SHA[run]
        print(run,h,flush=True)
        return p
    with ThreadPoolExecutor(2) as pool:
        return list(pool.map(one,m.itertuples()))


def fasta(p):
    with gzip.open(p,'rt') as f:
        g=None
        for line in f:
            if line.startswith('>'):
                if g is not None:yield g,''.join(buf)
                tag=re.search(r' gene_symbol:(\S+)',line)
                g=tag[1] if tag else '?'
                buf=[]
            else:buf.append(line.strip().upper())
        if g is not None:yield g,''.join(buf)


def words(f,k):
    # Include every annotated transcript for each target symbol, both strands.
    rc=str.maketrans('ACGT','TGCA')
    d=defaultdict(set)
    for g,x in fasta(f):
        if g in SRC:
            for s in (x,x.translate(rc)[::-1]):
                d[g].update(s[i:i+k] for i in range(len(s)-k+1))
    return d


def bank(d,k,out):
    paths=[d/f for f in FILES if f.endswith('.fa.gz')]
    a,b=[words(p,k) for p in paths]
    shared={g:a[g]&b[g] for g in SRC}
    auto=ahocorasick.Automaton()
    for g in SRC:
        for s in shared[g]:
            if not re.search('[^ACGT]',s):auto.add_word(s,(g,s))
    auto.make_automaton()
    bad=set()
    for p in paths:
        for g,x in fasta(p):
            for i,(h,w) in auto.iter(x):
                if g!=h:bad.add(w)
    # Both orientations of a nonunique word must be removed, even if the
    # conflicting cDNA has only one orientation in its FASTA file.
    rc=str.maketrans('ACGT','TGCA')
    bad.update([s.translate(rc)[::-1] for s in bad])
    good=ahocorasick.Automaton()
    rows=[]
    for g in SRC:
        keep={s for s in shared[g]-bad if not re.search('[^ACGT]',s)}
        rows.append([g,len(a[g]),len(b[g]),len(shared[g]),len(keep)])
        for s in keep:good.add_word(s,(g,s))
    good.make_automaton()
    pd.DataFrame(rows,columns='gene grcm38 balbcj shared retained'.split()).to_csv(out/f'eligible{k}.csv',index=False)
    return good


def count(run,path,aa,k):
    values=Counter();batches=Counter();distinct=defaultdict(set)
    qual=0
    with gzip.open(path,'rt',encoding='ascii') as f:
        for j in range(LIMIT):
            key,info=f.readline().strip().split(' ',1)
            assert key=='@'+run+'.'+str(j+1)
            batch=re.match('([A-Za-z0-9]+?L[0-9]+)C[0-9]+R[0-9]+',info)
            if not batch:raise ValueError('unrecognized header '+run)
            batches[batch[1]]+=1
            x=f.readline().strip()
            assert f.readline().startswith('+')
            q=f.readline().strip()
            assert len(x)==len(q)==50
            qual+=int(min(q)>='5')
            found=set();clean=set()
            for i,(g,w) in aa.iter(x):
                found.add(g)
                if min(q[i-k+1:i+1])>='5':clean.add(g)
            # No fractional counting. Reject any conflict within a read.
            if len(found)!=1:continue
            g=found.pop()
            values[g,'all']+=1
            if clean:
                values[g,'q20']+=1
                distinct[g].add(x)
                values[g,'early' if j<LIMIT//2 else 'late']+=1
    print(run,k,batches,qual,flush=True)
    return (batches,qual),{(g,v):values[g,v] if v!='distinct' else len(distinct[g])
                           for g in SRC for v in ['all','q20','early','late','distinct']}


def screen(d,m,paths,out):
    stats=[];meta=[]
    for k in [31,41]:
        aa=bank(d,k,out)
        totals=[]
        for row,p in zip(m.itertuples(),paths):
            (batches,qual),r=count(row.run_accession,p,aa,k)
            if k==31:
                for hdr,n in batches.items():meta.append([row.arm,hdr,n,qual/LIMIT,row.read_count])
            totals.append(r)
        q=pd.DataFrame(totals)
        eligible=pd.read_csv(out/f'eligible{k}.csv',index_col=0).retained
        for g,rule in sorted(q.columns):
            if not eligible[g]:continue
            a=q[(g,rule)].to_numpy()
            for z in [0,3]:
                c=a[z:z+3];b=a[z+6:z+9]
                stats.append([g,k,rule,'R' if z else 'L',sum(c),sum(b),min(c),max(c),min(b),max(b),
                              int(np.sum(c[:,None]>b)),np.log2((sum(c)+.5)/(sum(b)+.5))])
    v=pd.DataFrame(stats,columns='gene k rule side C B cMin cMax bMin bMax higher log2Ratio'.split())
    v.to_csv(out/'readcounts.csv',index=False,float_format='%.10g')
    w=pd.DataFrame(meta,columns='arm header count high_quality_fraction reported_reads'.split())
    z=w.groupby(['arm','header']).agg({'count':'sum','high_quality_fraction':'mean','reported_reads':'mean'})
    z.to_csv(out/'headers.csv',float_format='%.10g')


if __name__=='__main__':
    d=Path(sys.argv[1])
    fetch='--fetch' in sys.argv
    m=report(d,fetch)
    out=Path(sys.argv[2])
    out.mkdir(exist_ok=True,parents=True)
    if '--words' in sys.argv:
        for k in (31,41):bank(d,k,out)
    else:
        paths=getprefix(d,m,fetch)
        screen(d,m,paths,out)
