"""P60i and P63q. Select mouse Eda/Uchl1 candidates from public Sequel II runs.
A temporary derived cache of candidate mouse reads is local only. Do not distribute it.
"""
from pathlib import Path
import sys,os,io,hashlib,gzip,time,re,json,csv
from concurrent.futures import ThreadPoolExecutor,as_completed
from collections import Counter,defaultdict
import requests
import ahocorasick

REF='Mus_musculus.GRCm38.cdna.all.fa.gz'
REFSITE='https://ftp.ensembl.org/pub/release-102/fasta/mus_musculus/cdna/'
REFSHA='2947b18c23ca387ca5509a298c8feaa09b719c0110852851892e973da60ff655'
API='https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&fields=run_accession,experiment_accession,library_name,base_count,read_count,fastq_ftp,fastq_bytes,fastq_md5&format=tsv'
REPORTS={'SRX18486361':('SRR22522093','feb2b4c43a11e72e692c20bba5e8bfe55dc44240873490ceea6f5744368a100f'),
         'SRX18486362':('SRR22522095','ab98b1622a2131df4612d08e67e7245b1e574d96a1dde5680a51cf3aa5108c9e')}
MIB=1024**2


def cached(p,url,digest,fetch):
    if not p.is_file() and fetch:
        r=requests.get(url,timeout=180)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest()==digest,p
        p.write_bytes(r.content)
    with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest,p
    return p


def buffer(url,n,md5,prior=None):
    # Keep one compressed run in memory. Size ~0.8 GB.
    width=8*MIB
    v=bytearray(n)
    todo=set(range(0,n,width))
    def part(a):
        b=min(a+width,n)
        if a==0 and prior and prior.is_file():
            arr=prior.read_bytes()
            assert len(arr)==b
        else:
            with requests.get(url,headers={'Range':f'bytes={a}-{b-1}','Accept-Encoding':'identity'},stream=True,timeout=90) as r:
                if r.status_code!=206:raise ValueError(r.status_code)
                assert r.headers['Content-Range']==f'bytes {a}-{b-1}/{n}'
                arr=r.content
                assert len(arr)==b-a
        v[a:b]=arr
    for sweep in range(9):
        if sweep:time.sleep(min(2**sweep,48))
        errors=Counter()
        with ThreadPoolExecutor(max_workers=3 if sweep<2 else 2) as pool:
            jobs={pool.submit(part,t):t for t in sorted(todo)}
            for f in as_completed(jobs):
                try:
                    f.result()
                    todo.remove(jobs[f])
                except (requests.RequestException,AssertionError,ValueError) as e:
                    errors[type(e).__name__ if type(e)!=ValueError else str(e)]+=1
                if len(todo)%10==0:print(len(todo),'parts remaining',flush=True)
        print('sweep',sweep,len(todo),'missing',errors,flush=True)
        if not todo:break
    assert not todo,sorted(todo)
    assert hashlib.md5(v).hexdigest()==md5
    print('verified',md5,'sha256',hashlib.sha256(v).hexdigest(),flush=True)
    return io.BytesIO(v)


def rc(x):return x.translate(str.maketrans('ACGT','TGCA'))[::-1]


def coding(d,fetch):
    p=cached(d/REF,REFSITE+REF,REFSHA,fetch)
    seq={}
    with gzip.open(p,'rt') as f:
        track=None
        for row in f:
            if row.startswith('>'):
                m=re.search(r' gene_symbol:(Uchl1|Eda) ',row)
                track=(m[1],row[1:].split()[0]) if m else None
                if track:seq[track]=''
            elif track:seq[track]+=row.strip().upper()
    return seq


def bank(d,fetch,k=21):
    lookup=defaultdict(set)
    for (g,t),s in coding(d,fetch).items():
        for orient,x in [('+',s),('-',rc(s))]:
            for i in range(len(x)-k+1):
                w=x[i:i+k]
                if not re.search('[^ACGT]',w):lookup[w].add((g,orient))
    a=ahocorasick.Automaton()
    for w,hits in lookup.items():
        if len(hits)==1:a.add_word(w,next(iter(hits)))
    a.make_automaton()
    return a


def pull(d,exp,a,fetch,prior=None):
    run,h=REPORTS[exp]
    meta=cached(d/f'ena_long_{exp}.tsv',API.format(exp),h,fetch)
    rows=list(csv.DictReader(meta.open(),delimiter='\t'))
    row=next(r for r in rows if r['run_accession']==run)
    assert row['experiment_accession']==exp
    print(run,flush=True)
    local=d/(run+'_subreads.fastq.gz')
    if local.exists():
        with local.open('rb') as h:assert hashlib.file_digest(h,'md5').hexdigest()==row['fastq_md5']
        handle=local.open('rb')
    else:
        assert fetch
        url='https://'+row['fastq_ftp']
        assert url.startswith('https://ftp.sra.ebi.ac.uk/vol1/fastq/') and url.endswith('/'+local.name)
        handle=buffer(url,int(row['fastq_bytes']),row['fastq_md5'],prior)
    n=b=0
    sub=defaultdict(list)
    headers=Counter()
    with handle,gzip.open(handle,'rt',encoding='ascii') as f:
        for tag in f:
            n+=1
            assert tag.split()[0]=='@'+run+'.'+str(n)
            if '/ccs/' in tag:headers['ccs']+=1
            elif tag.strip().endswith(' '+str(n)+'/1'):headers['number']+=1
            else:headers['other']+=1
            s=f.readline().strip().upper()
            assert f.readline().startswith('+')
            q=f.readline().strip()
            assert len(s)==len(q)
            b+=len(s)
            counts=Counter(rec for end,rec in a.iter(s))
            # Save both orientations when both have at least ten matching windows.
            for (g,o),hits in counts.items():
                if hits>=10:sub[g].append((n,o,hits,s if o=='+' else rc(s)))
            if n%250000==0:print(n,'records',flush=True)
    assert (n,b)==(int(row['read_count']),int(row['base_count']))
    print(run,n,b,headers,{k:len(v) for k,v in sub.items()},flush=True)
    with gzip.open(d/(run+'.candidates.json.gz'),'wt') as h:json.dump(sub,h)


if __name__=='__main__':
    d=Path(sys.argv[1]);d.mkdir(parents=True,exist_ok=True)
    fetch='--fetch' in sys.argv
    aa=bank(d,fetch)
    for k in REPORTS:
        if len(sys.argv)>2 and sys.argv[2].startswith('SRX') and k!=sys.argv[2]:continue
        pull(d,k,aa,fetch)
