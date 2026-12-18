"""Read public aggregate tables in NIHMS267238. Do not redistribute source pages."""
import hashlib,sys,requests,pymupdf,csv,re
from pathlib import Path
from collections import namedtuple
from functools import lru_cache
from math import sqrt,floor
url='https://www.ebi.ac.uk/biostudies/files/S-EPMC3056353/NIHMS267238-supplement-01.pdf'
digest='6ae1a316aa2fa176bb074b1104f47b12332390c6388f2f12e1582d418b990d2d'
Cell=namedtuple('Cell','n m sd lo hi')
def save(name,rows):
    rows=list(rows)
    root=Path(__file__).resolve().parent/'results'
    root.mkdir(exist_ok=True)
    with (root/(name+'.csv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def source():
    if len(sys.argv)>1:b=Path(sys.argv[1]).read_bytes()
    else:
        r=requests.get(url,timeout=90);r.raise_for_status();b=r.content
    assert len(b)==271837 and hashlib.sha256(b).hexdigest()==digest
    return pymupdf.open(stream=b,filetype='pdf')
names=('thin_repeat','thin_pool','puree_repeat','puree_pool','solid_repeat','solid_pool')
arms=('placebo','active')
def film():
    d=source()
    text=' '.join((d[15].get_text()+d[16].get_text()).split())
    text=text[text.index('Vallecular Pooling and Repeated Swallow'):]
    single=r' (\d\.\d) ± (\d\.\d) \((\d)-(\d)\) (\d+)'
    pat=r'(Baseline|12 Mo\.|24 Mo\.)'+single*2
    rows=re.findall(pat,text)
    assert len(rows)==30
    found=re.findall(r'(Thin|Puree|Solid) (repeated swallow|vallecular pooling)( all subjects)?',text)
    assert [t.lower()+'_'+s[:(6 if s.startswith('repeat') else 0)]+('pool' if s.startswith('vallecular') else '') for t,s,q in found]==list(names)*2
    assert sum(bool(q) for t,s,q in found)==6
    out={}
    for j,r in enumerate(rows):
        group='all' if j<12 else 'initial'
        z=j//2 if j<12 else (j-12)//3
        visit=0 if r[0]=='Baseline' else int(r[0][:2])
        for a,i in zip(arms,[1,6]):
            m,s,lo,hi,n=r[i:i+5]
            k=(group,visit,names[z],a)
            assert k not in out
            out[k]=Cell(int(n),float(m),float(s),int(lo),int(hi))
    assert len(out)==60
    for k,c in out.items():
        g,v,_,a=k
        expect={('initial',0):(6,9),('initial',12):(4,6),('initial',24):(5,7),
            ('all',12):(21,17),('all',24):(23,21)}
        assert c.n==expect[g,v][arms.index(a)]
    return out
@lru_cache(None)
def reach(n,a,b):
    # Aggregate sum and squared sum only. No labeled data or case paths.
    if n==0:return frozenset([(0,0)])
    return frozenset((s+i,q+i*i) for s,q in reach(n-1,a,b) for i in range(a,b+1))
def halfup(x,m):
    return floor(m*x+.50000001)/m
def matches(x,v,rule,is_sd=False):
    if rule=='two_then_one':return halfup(halfup(x,100),10)==v
    if rule=='one_only':return halfup(x,10)==v
    return abs(x-v)<=(rule if is_sd else .05)+1e-7
def fit(c,unit=1,tol=.05):
    a,b=c.lo*unit,c.hi*unit
    out=set()
    for s,q in reach(c.n-2,a,b):
        total=s+a+b
        sq=q+a*a+b*b
        mean=total/(unit*c.n)
        sd=sqrt(max(0,(sq-total**2/c.n)/(c.n-1)))/unit
        if matches(mean,c.m,tol) and matches(sd,c.sd,tol,True):
            out.add((total,sq))
    return out
def nested(a,b,unit=1,tol=.05):
    # Enumerate compatible all, initial-subset and remaining aggregate sums.
    if a.lo>b.lo or a.hi<b.hi:return set()
    need=[]
    if b.lo>a.lo:need.append(a.lo*unit)
    if b.hi<a.hi:need.append(a.hi*unit)
    k=a.n-b.n-len(need)
    allowed=reach(k,a.lo*unit,a.hi*unit)
    out=set()
    for x,u in fit(a,unit,tol):
        for y,v in fit(b,unit,tol):
            if (x-y-sum(need),u-v-sum(z*z for z in need)) in allowed:
                out.add((x/unit,y/unit,(x-y)/unit))
    return out
if __name__=='__main__':
    D=film()
    checks=[]
    for unit,tol in [(1,.05),(2,.05),(1,.055),(1,.10),(1,"two_then_one"),(1,"one_only"),(2,"two_then_one")]:
        for (g,v,z,a),c in D.items():
            m=fit(c,unit,tol)
            ok=bool(nested(c,D['initial',v,z,a],unit,tol)) if g=='all' else ''
            checks.append(dict(step=1/unit,SD_tolerance=tol,group=g,month=v,domain=z,arm=a,
                               cell_fits=bool(m),nested_fits=ok))
    save('checks',checks)
