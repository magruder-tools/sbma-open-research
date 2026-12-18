"""P60i/P63q/P65. Reconcile per-library mouse full-length models and their assigned counts.
Cache only relevant gene structures plus counts for subsequent replays.
"""
from collections import Counter,defaultdict
from pathlib import Path
import gzip,io,csv,sys,re,hashlib,json,time
import requests

BASE=Path(__file__).resolve().parent
AGE=['4 day','10 day','14 day','25 day','36 day','2 month','18-20 month']
GENES='Eda Eda2r Uchl1 Atp2a1 Atp2a2 Sln Pln Chrng Chrne Cacna1s Clcn1 Bin1 Ryr1 Tnnt3'.split()
LOOK=re.compile(rb'gene_name "(' + b'|'.join(g.encode() for g in GENES) + rb')";')


def manifest():
    with (BASE/'atlas_sources.csv').open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==len(set(r['sample'] for r in rows))==28
    assert set(Counter(r['study'] for r in rows).values())=={2}
    assert Counter((r['age'],r['sex']) for r in rows)=={(age,s):2 for age in AGE for s in ['male','female']}
    return rows


def load(url,p,h,fetch):
    if p.exists():b=p.read_bytes()
    else:
        assert fetch,url
        r=requests.get(url,timeout=180)
        r.raise_for_status()
        b=r.content
    assert hashlib.sha256(b).hexdigest()==h,p
    return b


def check(d,r,fetch):
    gsm,study=r['sample'],r['study']
    u=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={study}&targ=all&form=text&view=quick'
    s=load(u,d/(study+'.txt'),r['geosha256'],fetch).decode().replace('\r','')
    assert 'gastrocnemius' in s.lower() and r['experiment'] in s
    blocks=s.split('^SAMPLE = ')[1:]
    assert len(blocks)==2
    v=next(z for z in blocks if z.startswith(gsm+'\n'))
    assert '!Sample_organism_ch1 = Mus musculus' in v
    assert '!Sample_instrument_model = Sequel II' in v
    assert '!Sample_characteristics_ch1 = age: '+r['age']+'\n' in v
    assert '!Sample_characteristics_ch1 = Sex: '+r['sex']+'\n' in v
    urls=[]
    for tag in ['counts','annotation']:
        name=r[tag]
        url=f'ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}'
        assert 'ftp://'+url+'\n' in v
        urls.append('https://'+url)
    return urls


def models(blob):
    seq=defaultdict(list)
    with gzip.open(io.BytesIO(blob),'rb') as f:
        for row in f:
            if b'\texon\t' not in row or b'gene_name "' not in row:continue
            m=LOOK.search(row)
            if not m:continue
            g=m[1].decode()
            a=row.decode().strip().split('\t')
            t=re.search('transcript_id "([^"]+)"',a[8])[1]
            seq[g,t].append([a[0],int(a[3]),int(a[4]),a[6]])
    return seq


def join(tab,gtf,exp):
    x=models(gtf)
    rows=[];total=0
    with gzip.open(io.BytesIO(tab),'rt') as f:
        c=csv.reader(f,delimiter='\t')
        header=next(c)
        assert len(header)==12 and header[3:5]==['annot_transcript_id','annot_gene_name']
        assert header[-1].endswith(exp)
        for a in c:
            n=int(a[-1])
            total+=n
            g,t=a[4],a[3]
            if g not in GENES or n==0:continue
            assert n>0 and (g,t) in x,(g,t)
            exon=sorted(x[g,t])
            assert len(exon)==int(a[6]),(g,t,len(exon),a[6])
            assert len(set((k[0],k[3]) for k in exon))==1
            # Preserve any reference-vs-model length discrepancy in the cache.
            length=sum(k[2]-k[1]+1 for k in exon)
            rows.append([g,t,n,a[9],a[10],int(a[7]),length,exon[0][0],exon[0][3],[i[1:3] for i in exon]])
    assert len(set((r[0],r[1]) for r in rows))==len(rows)
    return dict(total=total,rows=rows)


def entry(d,r,fetch):
    p=d/(r['sample']+'.models.json.gz')
    if not p.exists():
        u,v=check(d,r,fetch)
        tab=load(u,d/r['counts'],r['csha256'],fetch)
        gtf=load(v,d/r['annotation'],r['asha256'],fetch)
        x=join(tab,gtf,r['experiment'])
        x['source']=r
        with gzip.open(p,'wt') as f:json.dump(x,f)
    with gzip.open(p,'rt') as f:x=json.load(f)
    assert x['source']==r
    return x


def series(d):
    for r in manifest():
        yield r,entry(d,r,False)


if __name__=='__main__':
    d=Path(sys.argv[1]);d.mkdir(exist_ok=True,parents=True)
    todo=manifest()
    for step in range(5):
        keep=[]
        for r in todo:
            try:
                a=entry(d,r,'--fetch' in sys.argv)
                print(r['sample'],a['total'],len(a['rows']),sum(v[5]!=v[6] for v in a['rows']),flush=True)
            except requests.RequestException as e:
                print(r['sample'],type(e).__name__,flush=True)
                keep.append(r)
        if not keep:break
        todo=keep
        time.sleep(2**step)
    if keep:raise RuntimeError([x['sample'] for x in keep])
