"""P65d. Download verified compressed prefixes from public mouse libraries.
The local cache of matching read pairs is not an output for redistribution.
"""
from mouse import *
from concurrent.futures import ThreadPoolExecutor,as_completed
from collections import Counter
import io,sys,re,csv,time,gzip
import ahocorasick

HERE=Path(__file__).resolve().parent
ENA='https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1305455&result=read_run&fields=run_accession,experiment_accession,sample_accession,sample_title,experiment_title,library_name,library_strategy,library_source,library_selection,library_layout,instrument_model,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes,sra_ftp,submitted_ftp&format=tsv'
GEO='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE305395&targ=gsm&form=text&view=quick'
SOURCES={'p65ena.tsv':(ENA,'a9b561600be4f39595d6adba1ce186bc0847a1e20db8de35ce4da727facb68ce'),
         'GSE305395.txt':(GEO,'d9cc2936c654f7289210eaa1df367b63d9317fc4052f8397153a8fa6bf9f5b9d')}
WIDTH=8*1024**2
PARTS=10
LENGTH=151
N=1000000


def study(d,fetch):
    d.mkdir(exist_ok=True,parents=True)
    for name,(u,h) in SOURCES.items():
        p=d/name
        if not p.exists() and fetch:
            r=requests.get(u,timeout=60)
            r.raise_for_status()
            p.write_bytes(r.content)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==h
    m=(d/'GSE305395.txt').read_text()
    ena=list(csv.DictReader((d/'p65ena.tsv').open(),delimiter='\t'))
    out=[]
    for block in m.split('^SAMPLE = ')[1:]:
        gsm=block.splitlines()[0]
        title=re.search('!Sample_title = (.+)',block)[1]
        if not title.startswith('52w-'):continue
        arm,i=re.fullmatch('52w-(WT|AR113Q|ASO)([1-4])',title).groups()
        assert ('genotype: '+('wild-type' if arm=='WT' else 'AR113Q')+'\n') in block
        assert ('treatment: '+('ASO' if arm=='ASO' else 'vehicle')+'\n') in block
        assert 'tissue: Tibialis anterior' in block
        srx=re.search('!Sample_relation = SRA: .*term=(SRX[0-9]+)',block)[1]
        sample=re.search('!Sample_relation = BioSample: .*biosample/(SAMN[0-9]+)',block)[1]
        row,=[z for z in ena if z['experiment_accession']==srx]
        assert row['sample_accession']==sample and row['library_name']==gsm
        assert gsm+': '+title+' Mus musculus' in row['experiment_title']
        assert row['library_layout']=='PAIRED' and row['instrument_model']=='Illumina NovaSeq 6000'
        assert int(row['base_count'])==302*int(row['read_count'])
        out.append((arm,i,row))
    assert len({r['run_accession'] for a,i,r in out})==len(out)==12
    assert [(a,int(i)) for a,i,r in out]==[(a,i)for a in ['WT','AR113Q','ASO']for i in range(1,5)]
    return out


def screen(d,fetch):
    a=ahocorasick.Automaton(ahocorasick.STORE_INTS)
    words=set()
    # Broad prefilter only. Includes genomic segments and both possible paths.
    pieces=[region(d,'p65pln',fetch)]
    for _,(u,v,w) in paths(d,fetch).items():
        pieces.extend([u+v+w,u+w])
    for s in pieces:
        for t in [s,reverse(s)]:
            words.update(t[j:j+20] for j in range(len(t)-19))
    for w in words:a.add_word(w,1)
    a.make_automaton()
    return a


def get(row,prior=None):
    run=row['run_accession']
    urls=['https://'+u for u in row['fastq_ftp'].split(';')]
    sizes=list(map(int,row['fastq_bytes'].split(';')))
    assert len(urls)==len(sizes)==2
    for i,u in enumerate(urls):
        assert u.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/') and u.endswith(f'/{run}_{i+1}.fastq.gz')
    z=[bytearray(PARTS*WIDTH) for j in range(2)]
    def element(t):
        i,k=t
        a,b=k*WIDTH,(k+1)*WIDTH
        if i==k==0 and prior and prior.exists():
            payload=prior.read_bytes()
        else:
            with requests.get(urls[i],headers={'Range':f'bytes={a}-{b-1}','Accept-Encoding':'identity'},
                              timeout=100,stream=True) as r:
                if r.status_code!=206:raise ValueError(r.status_code)
                assert r.headers['Content-Range']==f'bytes {a}-{b-1}/{sizes[i]}'
                payload=r.content
        assert len(payload)==b-a
        z[i][a:b]=payload
    todo={(i,k)for i in [0,1] for k in range(PARTS)}
    for step in range(12):
        if step:time.sleep(min(30,2**step))
        bad=Counter()
        with ThreadPoolExecutor(3) as pool:
            jobs={pool.submit(element,t):t for t in sorted(todo)}
            for j in as_completed(jobs):
                try:
                    j.result();todo.remove(jobs[j])
                except (requests.RequestException,ValueError) as e:
                    bad[type(e).__name__ if type(e)!=ValueError else str(e)]+=1
        print(run,'sweep',step,'missing',len(todo),bad,flush=True)
        if not todo:break
    if todo:raise RuntimeError((run,todo))
    return z


def parse(z,row,a,out,expected):
    run=row['run_accession']
    digests=[hashlib.sha256(b).hexdigest() for b in z]
    if expected is not None:assert digests==expected
    stats=[Counter() for _ in range(2)]
    hits=0
    p=out/(run+'.matches.jsonl.gz')
    tmp=out/(run+'.partial.gz')
    with gzip.open(io.BytesIO(z[0]),'rb') as f,gzip.open(io.BytesIO(z[1]),'rb') as g,gzip.open(tmp,'wt',compresslevel=3) as h:
        for j in range(N):
            k1,c1=f.readline().rstrip().split(b' ',1)
            k2,c2=g.readline().rstrip().split(b' ',1)
            assert k1==k2 and k1==b'@'+run.encode()+b'.'+str(j+1).encode()
            assert c1.endswith(b'/1') and c2.endswith(b'/2') and c1[:-2]==c2[:-2]
            tile=b':'.join(c1.split(b':')[:4]).decode()
            s=f.readline().strip().decode()
            t=g.readline().strip().decode()
            assert f.readline().startswith(b'+') and g.readline().startswith(b'+')
            q=f.readline().strip()
            w=g.readline().strip()
            assert len(s)==len(t)==len(q)==len(w)==LENGTH
            stats[0][tile]+=1
            stats[1]['good1']+=int(min(q)>=53)
            stats[1]['good2']+=int(min(w)>=53)
            if next(a.iter(s),None) or next(a.iter(t),None):
                hits+=1
                h.write(json.dumps([j+1,s,t,q.decode(),w.decode()])+'\n')
    tmp.replace(p)
    print(run,hits,stats[0],flush=True)
    (out/(run+'.info.json')).write_text(json.dumps([digests,stats,hits,N]))


def analyze(d,out,fetch,expected,prior=None,md=None,a=None):
    if md is None:md=study(d,fetch)
    if a is None:a=screen(d,fetch)
    out.mkdir(exist_ok=True,parents=True)
    def submit(pool,r):
        run=r['run_accession']
        return pool.submit(get,r,(prior/(run+'_1.part')) if prior else None)
    todo=[]
    for arm,i,r in md:
        run=r['run_accession']
        p=out/(run+'.info.json')
        if p.exists() and (out/(run+'.matches.jsonl.gz')).exists():
            if expected is not None:assert json.loads(p.read_text())[0]==expected[run]
        else:todo.append(r)
    if not todo:return
    assert fetch
    with ThreadPoolExecutor(1) as pool:
        job=submit(pool,todo[0])
        for i,r in enumerate(todo):
            try:z=job.result()
            except RuntimeError as e:
                print('retry in a subsequent run',e,flush=True)
                z=None
            if i+1<len(todo):job=submit(pool,todo[i+1])
            if z is not None:parse(z,r,a,out,expected[r['run_accession']] if expected is not None else None)
            del z
    assert all((out/(r['run_accession']+'.info.json')).exists() for _,_,r in md)


if __name__=='__main__':
    analyze(Path(sys.argv[1]),Path(sys.argv[2]),'--fetch' in sys.argv,json.loads((HERE/'prefixes.json').read_text()))
