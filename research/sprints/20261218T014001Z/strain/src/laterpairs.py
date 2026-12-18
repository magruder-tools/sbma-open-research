"""X12k. Replication of paired spatial comparisons after the initial threshold miss."""
from pathlib import Path
import sys,gzip
import numpy as np,pandas as pd
from paired import calc,summarize,substantial
from paired_inputs import run as prep
from paired_check import direct,check
from extension import write,table,root
starts=[150000,250000,350000]
def get(cache,start):
    rows=[r for r in table('reads.tsv') if r['GSE']=='193539' and r['block']=='second']
    assert len(rows)==12
    record={};locations={}
    for r in rows:
        run=r['run']
        with gzip.open(cache/(run+'_R1_extended.gz'),'rb') as p,gzip.open(cache/r['file'],'rb') as q:
            for j in range(start*4):next(p);next(q)
            for j in range(100000):
                h=next(p).strip()
                g=next(q).strip()
                assert h.endswith(b'/1') and g==h[:-1]+b'2'
                rid,flow=h.split()
                assert rid==('@'+run+'.'+str(start+j+1)).encode()
                inst,num,fc,lane,tile,x,y=flow[:-2].split(b':')
                assert (inst,num,fc,lane)==(b'A01083',b'33',b'HMY5CDRXX',b'1')
                tile,x,y=int(tile),int(x),int(y)
                locations.setdefault((run,tile),[]).append((x,y))
                a,b=next(p).strip(),next(q).strip()
                assert len(a)==len(b)==151 and next(p)[0:1]==next(q)[0:1]==b'+'
                assert len(next(p).strip())==len(next(q).strip())==151
                seq=a+b;v=(r['group'],run,tile,x,y)
                pair=record.setdefault(seq,[])
                if len(pair)<3:pair.append(v)
    result=[]
    for s,p in record.items():
        if len(p)==2:
            u,v=sorted(p)
            result.append((u,v,substantial(s[:151]) and substantial(s[151:])))
    return locations,result
def review(dest):
    pairs=[];sums=[]
    for start in [0]+starts:
        d=(dest/str(start)) if start else (root/'results')
        a=pd.read_csv(d/'x12_pairs.csv');a['skip']=start;sums.append(a)
        s=pd.read_csv(d/'x12_runpairs.csv')
        s=s[(s.quality=='complex')&(s['first']!=s['second'])].copy()
        assert len(s)==66
        s['skip']=start
        pairs.append(s)
    s=pd.concat(sums)
    s.to_csv(dest/'x12_blocks.csv',index=False,float_format='%.10g')
    v=pd.concat(pairs)
    src={r['run']:r['group'] for r in table('reads.tsv') if r['GSE']=='193539'}
    v['pair']=v['first'].map(src)+v['second'].map(src)
    v.to_csv(dest/'x12_blockpairs.csv',index=False,float_format='%.10g')
    later=s[(s.quality=='complex')&(s.skip>0)].groupby('group').sum(numeric_only=True)
    print(later[['near500','exp500','near2500','exp2500']].round(4))
    z=[]
    for d in [500,2500,100,1000,5000]:
        u=v.copy()
        u['excess']=u['near'+str(d)]-u['exp'+str(d)]
        a=u.pivot(index=['pair','first','second'],columns='skip',values='excess')
        a['later']=a[starts].sum(1)
        p=a-a.groupby(level=0).transform('mean')
        for key in starts+['later']:
            z.append(dict(distance=d,comparison=key,pearson=a[0].corr(a[key]),
                       rank=a[0].corr(a[key],method='spearman'),
                       centered=p[0].corr(p[key]),centered_rank=p[0].corr(p[key],method='spearman')))
    write(z,dest/'x12_stability.csv')
def run(cache,dest):
    assert dest!=root and root not in dest.parents
    prep(cache)
    for start in starts:
        path=dest/str(start)
        path.mkdir(exist_ok=True,parents=True)
        print('Starting at offset',start,flush=True)
        v=calc(*get(cache,start))
        summarize(v,path)
        check(direct(cache,start),pd.read_csv(path/'x12_runpairs.csv'))
    review(dest)
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
