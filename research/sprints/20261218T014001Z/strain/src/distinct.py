"""Independent string lookups of strain differences across mouse reads."""
from pathlib import Path
import csv,sys,gzip
from collections import Counter,defaultdict
from itertools import islice
def bank(candidates,retained):
    records={int(v[0]):v for v in csv.reader(retained.open(),delimiter='\t')}
    rev=str.maketrans('ACGT','TGCA')
    w={}
    for i,(chrom,p,a,b,gene,seq) in enumerate(csv.reader(candidates.open(),delimiter='\t')):
        if i not in records:continue
        tab=records[i]
        assert seq[15]==a and a!=b and len(seq)==31 and tab[1:4]==[chrom,p,gene]
        assert (a,b)==tuple('ACGT'[int(x)] for x in tab[4:])
        for c in 'ACGT':
            test=seq[:15]+c+seq[16:]
            for x in [test,test.translate(rev)[::-1]]:
                assert x.encode() not in w
                w[x.encode()]=(i,0 if c==a else 1 if c==b else 2)
    return w

def verify(files,skip,expected,db):
    target=defaultdict(Counter)
    for t in csv.reader(expected.open(),delimiter='\t'):
        for j in range(3):
            if int(t[j+8]):target[t[0]][int(t[1]),j]=int(t[j+8])
    for run,p in files.items():
        got=Counter()
        with gzip.open(p,'rb') as r:
            for _ in range(4*skip):next(r)
            for n in range(100000):
                rid=next(r).split()[0]
                assert rid==('@'+run+'.'+str(skip+n+1)).encode()
                seq=next(r).strip()
                assert next(r)[0:1]==b'+'
                q=next(r).strip()
                assert len(seq)==len(q)
                for j in range(len(seq)-30):
                    k=db.get(seq[j:j+31])
                    if k and q[j+15]>=63 and min(q[j:j+31])>=53:
                        got[k]+=1
        assert got==target[run],(run,len(got),len(target[run]),(got-target[run]).most_common(5))
        print('Matched',run,skip,len(got),sum(got.values()),flush=True)

