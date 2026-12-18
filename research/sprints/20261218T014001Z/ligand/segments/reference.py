"""P60a. Reconcile two reference annotation sets for mouse Eda."""
from pathlib import Path
from itertools import product
import json,gzip,re,hashlib,sys,requests
import pandas as pd
import numpy as np

BASE=Path(__file__).resolve().parent
SOURCES=json.loads((BASE/'sources.json').read_text())
SOURCES['mm10.gz']=['https://hgdownload.soe.ucsc.edu/goldenPath/mm10/database/refGene.txt.gz',
                    'fab8ea8282ea60cf6d9bd17ac3ef2c91bbf3abd47c3ca7c0054b3196a7276fa1']
A1='NM_010099.2';A2='NM_001177937.1';A3='NM_001177939.1'
SEP=['SRP196460','SRP219834']


def sources(d,fetch,subset=None):
    d.mkdir(exist_ok=True,parents=True)
    for name,(url,sha) in SOURCES.items():
        if subset is not None and name not in subset:continue
        p=d/name
        if not p.exists() and fetch:
            r=requests.get(url,timeout=180)
            r.raise_for_status()
            assert hashlib.sha256(r.content).hexdigest()==sha,name
            p.write_bytes(r.content)
        with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==sha,name


def fasta(path):
    tmp={}
    for x in path.read_text().splitlines():
        if x.startswith('>'):
            key=x[1:].split()[0]
            assert key not in tmp
            tmp[key]=''
        else:tmp[key]+=x.strip()
    return tmp


def explain(d,out):
    proteins=fasta(d/'refprot.fa');nt=fasta(d/'refdna.fa')
    swiss=[next(iter(fasta(d/('O54693'+s+'.fasta')).values())) for s in ['','-2','-3']]
    assert swiss==[proteins[i] for i in ['NP_034229.1','NP_001171408.1','NP_001171410.1']]
    assert swiss[0][:306]+swiss[0][308:]==swiss[1]
    assert swiss[1][:264]+swiss[1][267:]==swiss[2]
    u=json.loads((d/'O54693.json').read_text())
    f={r['featureId']:(r['location']['start']['value'],r['location']['end']['value'])
        for r in u['features'] if r['type']=='Alternative sequence'}
    assert f['VSP_006471']==(307,308) and f['VSP_006469']==(265,267)
    ends=pd.read_table(d/'mm10.gz',header=None)
    matches=ends.loc[ends[12]=='Eda'].set_index(1)
    assert set(matches.index)==set(x.split('.')[0] for x in nt)
    genetic=dict(zip(map(''.join,product('TCAG',repeat=3)),
        'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
    table=[];ref={}
    for acc,x in nt.items():
        a=matches.loc[acc.split('.')[0]]
        assert a[2]=='chrX' and a[3]=='+'
        bounds=lambda k:np.array(list(map(int,a[k].rstrip(',').split(','))))
        p,q=bounds(9),bounds(10)
        assert len(x)==sum(q-p)
        # Translate only the CDS defined by the matching public annotation.
        pos=np.concatenate([np.arange(i,j) for i,j in zip(p,q)])
        seq=''.join(x[i] for i in np.flatnonzero((pos>=a[6])&(pos<a[7])))
        assert len(seq)%3==0
        v=''.join(genetic[seq[i:i+3]] for i in range(0,len(seq),3))
        assert v.endswith('*') and v.count('*')==1
        ref[acc]=v[:-1]
        k=int(np.flatnonzero((p==100395018)|(p==100395027))[0])
        ids=[n for n,y in proteins.items() if y==ref[acc]]
        table.append([acc,*[int(v) for v in (p[k]+1,q[k],p[k+1]+1)],len(v)-1,','.join(ids)])
    assert [ref[n] for n in (A1,A2,A3)]==swiss
    t=pd.DataFrame(table,columns='accession acceptor exon_end next_start length exact_match'.split())
    t.to_csv(out/'eda_mm10.csv',index=False)
    g=json.loads((d/'Eda.json').read_text())
    assert g['assembly_name']=='GRCm39' and g['seq_region_name']=='X'
    tmp=[]
    for x in g['Transcript']:
        intervals=x['Exon']
        for a,b in zip(intervals,intervals[1:]):
            if a['start'] in (99438625,99438634):
                tmp.append([x['id'],a['start'],a['end'],b['start'],x.get('Translation',{}).get('length')])
    y=pd.DataFrame(tmp,columns='transcript acceptor exon_end next_start length'.split())
    assert len(y[(y.acceptor==99438625)&(y.exon_end==99438749)&(y.next_start==99440511)])==0
    y.to_csv(out/'eda_mm39.csv',index=False)
    print('Curated reference lengths',list(map(len,swiss)),len(nt),'RefSeq records')


if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3])
    out.mkdir(exist_ok=True,parents=True)
    sources(d,'--fetch' in sys.argv)
    explain(d,out)
