"""P65b. Count terminal splice patterns in 28 long-read mouse gastrocnemius quantifications."""
from mouse import *
from itertools import product
from collections import Counter
import sys
import pandas as pd
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'ligand'/'segments'))
from atlas import AGE,series
from patterns import junctions
from molecules import cached

REFS={
'p65pi':('Q8R429','2b2ded81a35a334918f141c7ec2473772fb4ba95e07cc7d6d5b60e1b16ae809a'),
'p65x':('O55143','2ad409a989127fc9aad0274ae774dc28574868d2794447bb75c2c6e07fe383fb')}


def validate(d,fetch):
    q=[]
    for label,(acc,h) in REFS.items():
        p=cached(d/(label+'.json'),'https://rest.uniprot.org/uniprotkb/'+acc+'.json',h,fetch)
        r=json.loads(p.read_text())
        assert r['primaryAccession']==acc
        q.append(r['sequence']['value'])
    a,b=q
    v=next(f for f in r['features'] if f['type']=='Alternative sequence' and f['featureId']=='VSP_000359')
    aa=b[:v['location']['start']['value']-1]+v['alternativeSequence']['alternativeSequences'][0]
    genetic=dict(zip(map(''.join,product('TCAG',repeat=3)),'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
    def translate(p,k):
        x=reverse(''.join(p))
        t=''.join(genetic[x[i:i+3]] for i in range(k,len(x)-2,3))
        assert '*' in t
        return t.split('*')[0]
    seq=paths(d,fetch)
    c=translate(seq['Atp2a1'],0)
    y=translate(seq['Atp2a1'][::2],0)
    assert a.endswith(c) and len(c)==40 and y==c[:-1]+'DPEDERRK'
    z,w=translate(seq['Atp2a2'],1),translate(seq['Atp2a2prox'],1)
    assert aa.endswith(z) and b.endswith(w) and len(z)>80
    print('validated lengths',len(c),len(y),len(z),len(w))


def counts(x):
    a=Counter()
    for g,t,n,kind,sub,nt,bp,chrom,strand,ex in x['rows']:
        if g in ['Chrng','Chrne','Sln']:a[g]+=n
        if g not in ['Atp2a1','Atp2a2']:continue
        assert strand=='-'
        edges=junctions(ex)
        a[g]+=n
        if g=='Atp2a1':
            assert chrom=='chr7'
            e= (126446126,126446545) in edges
            f= (126446586,126446871) in edges
            z= (126446126,126446871) in edges
            assert not ((e or f) and z)
            if e:a['incl22to23']+=n
            if f:a['incl21to22']+=n
            if e and f:a['inclBoth']+=n
            if z:a['skip']+=n
            if not ((e and f) or z):a['other1']+=n
        else:
            assert chrom=='chr5'
            u=(122454304,122457303) in edges
            v=any(l<=122457151 and r>=122457426 for l,r in ex)
            f=(122457426,122457512) in edges
            assert not (u and v)
            if u:a['distal']+=n
            if v:a['prox']+=n
            if u and f:a['distalFull']+=n
            elif v and f:a['proxFull']+=n
            else:a['other2']+=n
    assert a['inclBoth']+a['skip']+a['other1']==a['Atp2a1']
    assert a['distalFull']+a['proxFull']+a['other2']==a['Atp2a2']
    a['assigned']=x['total']
    return a


def profile(d,out):
    lib=[]
    for r,x in series(d):
        a=counts(x)
        lib.append(dict(age=r['age'],sex=r['sex'],**a))
    tbl=pd.DataFrame(lib).fillna(0)
    keys='assigned Atp2a1 incl21to22 incl22to23 inclBoth skip other1 Atp2a2 distal prox distalFull proxFull other2 Chrng Chrne Sln'.split()
    results=[]
    samples=[]
    for age in AGE:
        for sex in ['both','male','female']:
            v=tbl.loc[(tbl.age==age)&((tbl.sex==sex)|(sex=='both')),keys]
            assert len(v)==(4 if sex=='both' else 2)
            results.append([age,sex,len(v),*v.sum().astype(int)])
            for ratio,nums,dens in [
               ('1b','skip',['skip','inclBoth']),('1bJ21','skip',['skip','incl21to22']),
               ('1bJ23','skip',['skip','incl22to23']),('1unresolved','other1',['Atp2a1']),
               ('2b','proxFull',['distalFull','proxFull']),('2unresolved','other2',['Atp2a2']),
               ('gamma','Chrng',['Chrng','Chrne']),('Sln_perM','Sln',['assigned'])]:
                y=v[nums]
                n=v[dens].sum(axis=1)
                p=y/n
                drop=(y.sum()-y)/(n.sum()-n)
                scale=1e6 if ratio=='Sln_perM' else 100
                samples.append([age,sex,ratio,p.count(),n.sum(),*[z*scale for z in
                                [y.sum()/n.sum(),p.mean(),p.median(),p.min(),p.max(),drop.min(),drop.max()]]])
    out.mkdir(exist_ok=True,parents=True)
    for fn,rows,header in [
        ('stage',results,['age','sex','n']+keys),
        ('shares',samples,'age sex ratio n observations pooled mean median min max dropMin dropMax'.split())]:
        pd.DataFrame(rows,columns=header).to_csv(out/(fn+'.csv'),index=False,float_format='%.9g')


if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3])
    validate(d,'--fetch' in sys.argv)
    profile(d,out)
