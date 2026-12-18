"""X12f. Independent Python check of exact RNA votes, read coordinates and sequence repetition."""
import csv,gzip,sys,hashlib
from pathlib import Path
from collections import Counter,defaultdict
import numpy as np
from distinct import bank
from prepare import table
from extension import write

def verify_one(db,run,fn,tallies,dest):
    expected=Counter()
    for t in csv.reader(tallies.open(),delimiter='\t'):
        if t[0]!=run:continue
        for j in range(3):
            if int(t[j+8]):expected[int(t[1]),j]=int(t[j+8])
    rows=[];got=Counter();tiles=Counter()
    packed=np.empty(750000,dtype='uint64')
    with gzip.open(fn,'rb') as stream:
        for _ in range(4*700000):next(stream)
        for n in range(750000):
            rid,h=next(stream).split()
            assert rid==('@'+run+'.'+str(700001+n)).encode() and h.endswith(b'/2')
            inst,serial,flow,lane,tile,x,y=h[:-2].split(b':')
            assert (inst,serial,flow,lane)==(b'A01083',b'33',b'HMY5CDRXX',b'1')
            t,x,y=int(tile),int(x),int(y)
            assert 0<t<65536 and 0<=x<2**24 and 0<=y<2**24
            packed[n]=(t<<48)|(x<<24)|y
            tiles[t]+=1
            seq=next(stream).strip()
            assert next(stream)[0:1]==b'+'
            q=next(stream).strip()
            assert len(seq)==len(q)==151
            for j in range(len(seq)-30):
                k=db.get(seq[j:j+31])
                if k and q[j+15]>=63 and min(q[j:j+31])>=53:
                    got[k]+=1
                    rows.append((run,n,t,k[0],k[1],hashlib.blake2b(seq,digest_size=16).hexdigest()))
    assert expected==got
    with (dest/(run+'.digest')).open('w') as f:
        csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)
    np.save(dest/(run+'.npy'),packed)
    print(run,dict(tiles),sum(got.values()),flush=True)

def collect(cache,work,out,lab):
    out.mkdir(exist_ok=True,parents=True)
    db=bank(work/'candidates.tsv',work/'rb31.tsv')
    for v in table('extended_'+lab+'.tsv'):
        verify_one(db,v['run'],cache/v['file'],work/(lab.lower()+'_full.tsv'),out)
if __name__=='__main__':collect(*(Path(p).resolve() for p in sys.argv[1:-1]),sys.argv[-1])
