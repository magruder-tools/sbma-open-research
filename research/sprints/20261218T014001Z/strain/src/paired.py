"""X12j. Match full paired-end sequences and inspect spatial separation, public mouse reads only."""
from pathlib import Path
import math,itertools,gzip,sys
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
from collections import defaultdict,Counter
from extension import table,root,write,download
def substantial(s):
    counts=[s.count(c) for c in b'ACGT']
    return sum(counts)==151 and max(counts)<=.45*151 and len({s[i:i+6] for i in range(146)})>=60
def scan(cache,n):
    first=[r for r in table('reads.tsv') if r['GSE']=='193539' and r['block']=='first']
    second={r['run']:r for r in table('reads.tsv') if r['GSE']=='193539' and r['block']=='second'}
    db={};many=set();points=defaultdict(list)
    for row in first:
        run=row['run'];tag=row['group']
        for r in (row,second[run]):download(r,cache)
        with gzip.open(cache/row['file'],'rb') as a,gzip.open(cache/second[run]['file'],'rb') as b:
            for i in range(n):
                h=next(a).rstrip()
                h2=next(b).rstrip()
                assert h[:-1]==h2[:-1] and h[-2:]==b'/1' and h2[-2:]==b'/2'
                rid,h=h.split()
                assert rid==('@'+run+'.'+str(i+1)).encode()
                inst,serial,flow,lane,tile,x,y=h[:-2].split(b':')
                assert (inst,serial,flow,lane)==(b'A01083',b'33',b'HMY5CDRXX',b'1')
                tile,x,y=int(tile),int(x),int(y)
                points[run,tile].append((x,y))
                left=next(a).strip();right=next(b).strip()
                assert len(left)==len(right)==151 and next(a)[:1]==next(b)[:1]==b'+'
                assert len(next(a).strip())==len(next(b).strip())==151
                s=left+right
                p=(tag,run,tile,x,y)
                if s not in db:db[s]=[p]
                elif len(db[s])==1:db[s].append(p)
                else:many.add(s)
    assert len(first)==12 and sum(map(len,points.values()))==12*n
    pairs=[]
    for s,f in db.items():
        if len(f)==2 and s not in many:
            a,b=sorted(f)
            pairs.append((a,b,substantial(s[:151]) and substantial(s[151:])))
    return points,pairs
def calc(points,pairs):
    trees={k:cKDTree(v) for k,v in points.items()}
    rows=[]
    for a,b,ok in pairs:
        label=a[0]+b[0] if a[1]!=b[1] else a[0]+'_within'
        same=a[2]==b[2]
        dist=max(abs(a[3]-b[3]),abs(a[4]-b[4])) if same else 1_000_000
        r=dict(pair=label,first=a[1],second=b[1],complex=ok,same=int(same))
        for d in [100,500,1000,2500,5000]:
            avg=[]
            if same:
                for x,y in [(a,b),(b,a)]:
                    t=trees[y[1],y[2]]
                    same_run=int(x[1]==y[1])
                    k=t.query_ball_point(x[3:],d,p=np.inf,return_length=True)-same_run
                    assert t.n>same_run
                    avg.append(k/(t.n-same_run))
            r['near'+str(d)]=int(dist<=d)
            r['exp'+str(d)]=sum(avg)/2
        rows.append(r)
    return pd.DataFrame(rows)
def summarize(t,out):
    fields=['same']+[c for c in t if c.startswith(('near','exp'))]
    rows=[];runs=[]
    for quality,src in [('all',t),('complex',t[t.complex])]:
        for label,g in list(src.groupby('pair'))+[('W_vs_D_or_T',src[src.pair.isin(['DW','TW'])])]:
            rows.append(dict(quality=quality,group=label,pairs=len(g),**g[fields].sum().to_dict()))
        for (u,v),g in src.groupby(['first','second']):
            runs.append(dict(quality=quality,first=u,second=v,pairs=len(g),**g[fields].sum().to_dict()))
    write(rows,out/'x12_pairs.csv')
    write(runs,out/'x12_runpairs.csv')
def run(cache,out):
    assert root!=out and root not in out.parents
    points,pairs=scan(cache,100000)
    t=calc(points,pairs)
    summarize(t,out)
if __name__=='__main__':run(*(Path(p).resolve() for p in sys.argv[1:]))
