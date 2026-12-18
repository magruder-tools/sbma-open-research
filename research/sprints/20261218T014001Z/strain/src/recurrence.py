"""X12h. Conditional random-label calculation within a single, prespecified anchor per read."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from math import comb
from collections import Counter
def nullprob(sizes,r):
    """Exact probabilities for r recipient sequences with a counterpart retained in the source.
    All assignments of r labels among the records at an anchor are equally likely under the reference.
    """
    n=sum(sizes)
    if r==n:return np.array([1.])
    if r==1:
        p=sum(c for c in sizes if c>1)/n
        return np.array([1-p,p])
    # The recurrence counts selections, marking whether a sequence was taken in its entirety.
    d={(0,0):1}
    single=sum(c==1 for c in sizes)
    if single:d={(j,0):comb(single,j) for j in range(min(single,r)+1)}
    big=sum(c for c in sizes if c>r)
    keep=[c for c in sizes if 1<c<=r]+([big] if big else [])
    for m in keep:
        h=Counter()
        for (num,t),count in d.items():
            for j in range(min(m,r-num)+1):
                h[num+j,t+(j if j<m else 0)]+=count*comb(m,j)
        d=h
    values=[d.get((r,j),0) for j in range(r+1)]
    assert sum(values)==comb(n,r)
    return np.array([v/comb(n,r) for v in values])
def verify():
    from itertools import combinations
    for sizes in [[1,1,1,1],[2,1],[1,2,3,4],[2,2,3],[5,1,2,1,1],[3]]:
        records=[i for i,s in enumerate(sizes) for _ in range(s)]
        n=len(records)
        for r in range(1,n+1):
            d=Counter()
            for choice in combinations(range(n),r):
                outside=set(records[i] for i in range(n) if i not in choice)
                d[sum(records[i] in outside for i in choice)]+=1
            p=nullprob(sizes,r)
            assert set(d).issubset(set(range(len(p))))
            np.testing.assert_allclose(p,np.array([d[j]/comb(n,r) for j in range(len(p))]),atol=1e-14)

def test(q,to,src,key):
    a=q[q.group.isin([to]+src)].copy()
    a=a.sort_values('id').drop_duplicates(['run','read'])
    r=a[a.group==to]
    sub=a[a.id.isin(r.id)]
    p=np.array([1.])
    counts=Counter()
    for i,h in sub.groupby('id'):
        t=h[h.group==to]
        s=h[h.group!=to]
        p=np.convolve(p,nullprob(list(h['hash'].value_counts()),len(t)))
        for z in t.itertuples():
            m=s[s['hash']==getattr(z,'digest')]
            if len(s):counts['anchor_covered']+=1
            if not len(m):continue
            counts['matched']+=1
            nearby=m[m.tile==z.tile]
            if not len(nearby):continue
            counts['tile']+=1
            dist=np.maximum(abs(nearby.x-z.x),abs(nearby.y-z.y))
            if dist.min()<=2500:counts['near2500']+=1
            if dist.min()<=100:counts['near100']+=1
    y=counts['matched']
    cdf=p.cumsum()
    assert abs(p.sum()-1)<1e-8 and len(p)>y
    return dict(target=to,sources='+'.join(src),panel=key,reads=len(r),anchors=r.id.nunique(),
      with_source_anchor=counts['anchor_covered'],matched=y,same_tile=counts['tile'],
      near2500=counts['near2500'],near100=counts['near100'],null_mean=np.arange(len(p)) @ p,
      q025=np.searchsorted(cdf,.025),q975=np.searchsorted(cdf,.975),lo_tail=p[:y+1].sum(),hi_tail=p[y:].sum())
def run(work,tracks,out):
    from extension import root,os,read,write,six
    assert out!=root and root not in out.parents
    os.chdir(work)
    base=pd.concat([read('w_full.tsv'),read('dt_full.tsv')])
    table=base.drop_duplicates('id').set_index('id')[['gene','chr']]
    frame=[]
    for run,g in base.groupby('run'):
        u=pd.read_csv(tracks/(run+'.digest'),sep='\t',names=['run','read','tile','id','allele','hash'])
        v=np.load(tracks/(run+'.npy'),allow_pickle=False)[u.read.to_numpy()]
        u['x']=((v>>24)&0xffffff).astype('int64')
        u['y']=(v&0xffffff).astype('int64')
        u['group']=g.group.iloc[0];u['digest']=u['hash']
        frame.append(u)
    q=pd.concat(frame,ignore_index=True).join(table,on='id')
    q=q[~q.chr.isin(six)]
    results=[]
    for to,src,k in [('W',['D','T'],0),('W',['D'],0),('W',['T'],0),('D',['W'],1),('T',['W'],1)]:
        v=q[q.allele==k]
        if k==0:
            x=pd.read_csv(root/'results'/'x12_genes.csv')
            selected=x.loc[x.strength.ge(10),'gene']
        else:
            x=pd.read_csv(root/'results'/'x12_high_genes.csv')
            selected=x.loc[x.label.eq(to),'gene']
        results.append(test(v,to,src,'all'))
        v=v[v.gene.isin(selected)]
        if k==1:
            from report import counts
            w=counts(base[base.group=='W'])
            v=v[v.id.isin(w[w.f>=.9].index)]
        results.append(test(v,to,src,'limb10' if k==0 else 'Whigh_W90'))
    write(results,out/'x12_recurrence.csv')
if __name__=='__main__':
    verify()
    run(*(Path(p).resolve() for p in sys.argv[1:]))
