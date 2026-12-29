"""Exact within-pair identification regions from published counts. No individual reconstructions."""
from common import *
from figures import frequencies,N
from itertools import combinations
from collections import Counter

def allocations(n,caps):
    if len(caps)==1:
        if 0<=n<=caps[0]:yield (n,)
        return
    for v in range(max(0,n-sum(caps[1:])),min(n,caps[0])+1):
        for rest in allocations(n-v,caps[1:]):yield (v,)+rest

def joint(rows,cols):
    """Yield all tables with given margins in order missing, negative, mild, larger."""
    if len(rows)==1:
        if sum(cols)==rows[0]:yield (cols,)
        return
    for a in allocations(rows[0],cols):
        residual=tuple(k-v for k,v in zip(cols,a))
        for rest in joint(rows[1:],residual):yield (a,)+rest

def details(v,i):
    k=v[1:,1:].sum()
    l=v[i:,1:i].sum()
    r=v[1:i,i:].sum()
    both=v[i:,i:].sum()
    return list(map(int,[k,l,r,both,k-l-r-both]))

def summarize(pair,assume,level,counts):
    def fraction(u,n):return np.divide(u,n,where=n>0,out=np.full(len(u),np.nan))
    a=np.array(list(counts.keys()))
    assert len(a)>0
    k,l,r,pp,nn=a.T
    assert (k==l+r+pp+nn).all()
    p=np.array([signp(g,h) for g,h in zip(l,r)])
    result=dict(first=pair[0],second=pair[1],assumption=assume,threshold=level,
                feasible_distinct_tables=len(a))
    for z,b in [('both_examined',k),('positive_first_only',l),('positive_second_only',r),
                ('positive_both',pp),('negative_both',nn),
                ('share_first_only',l/k),('share_second_only',r/k),
                ('net_share',(l-r)/k),('increment_when_second_negative',fraction(l,l+nn)),
                ('increment_when_first_negative',fraction(r,r+nn)),('paired_p',p)]:
        nonempty=b[np.isfinite(b)]
        result[z+'_min']=nonempty.min() if len(nonempty) else np.nan
        result[z+'_max']=nonempty.max() if len(nonempty) else np.nan
    return result

def panel(pair,df,sizes,unions):
    lvls=[Counter(),Counter()]
    def marg(m):
        low,high=df[m]
        return (40-N[m],N[m]-low,low-high,high)
    for x in joint(marg(pair[0]),marg(pair[1])):
        if sizes and 40-x[0][0] not in sizes:continue
        if unions and 40-sum(x[i][j] for i in (0,1) for j in (0,1)) not in unions:continue
        v=np.array(x)
        for i in [2,3]:lvls[i-2][tuple(details(v,i))]+=1
    return lvls

def binary(row,second,positive1,positive2):
    # Each endpoint is deliberately isolated. This gives conservative bounds
    # when additional constraints on another muscle might shrink the set.
    a=(40-row,row-positive1,positive1)
    b=(40-second,second-positive2,positive2)
    return {tuple(details(np.asarray(t),2)) for t in joint(a,b)}

def run(out,freq):
    df={m:[i[2] for i in a] for m,a in freq.items()}
    results=[];full=[]
    for pair,examined,pos in [(('Del','Trap'),37,35),(('ADM','APB'),35,15)]:
        for tag,sz,un in [('inset',[examined],[pos]),('positive_total_only',[],[pos]),
                          ('one_count_either_way',[examined],[pos-1,pos,pos+1]),('margins_only',[],[])]:
            for level,c in zip([5,10],panel(pair,df,sz,un)):
                results.append(summarize(pair,tag,level,c))
                for (k,g,h,pp,nn) in sorted(c):
                    full.append(dict(first=pair[0],second=pair[1],assumption=tag,threshold=level,
                          paired=k,first_only=g,second_only=h,both_positive=pp,both_negative=nn,paired_p=signp(g,h)))
                if tag=='margins_only':
                    i=int(level==10);a,b=pair
                    assert set(c)==binary(N[a],N[b],df[a][i],df[b][i])
    for a in ('Del','Trap'):
        for b in ('APB','ADM'):
            for i,level in enumerate([5,10]):
                k=binary(N[a],N[b],df[a][i],df[b][i])
                results.append(summarize((a,b),'margins_only',level,{x:1 for x in k}))
    k=binary(37,35,35,15)
    results.append(summarize(('Proximal','Distal'),'inset',5,{x:1 for x in k}))
    save(out,'paired_extremes',results)
    # Full table only for the reported regional thresholds and one-count sensitivity.
    save(out,'panel_solutions',[r for r in full if r['assumption'] in ('inset','one_count_either_way')])
if __name__=='__main__':
    root,out=inputs()
    run(out,frequencies(article(root,13325735)))
