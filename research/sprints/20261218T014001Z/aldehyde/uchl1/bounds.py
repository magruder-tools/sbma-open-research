"""P59h. Sharp aggregate limits on detection in mouse nuclei.
No barcode-level data are needed for these bounds.
"""
from math import ceil,floor
from pathlib import Path
import numpy as np
import pandas as pd
from integer import allocation
from sn_input import GENES
import clusters,sys


def limits(n,y,widen=1):
    # Inclusive rounding bounds. Observed fractions in the tables have three decimals.
    k=int(round(y*1000))
    assert abs(k-y*1000)<1e-6
    return max(0,((2*k-widen)*n+1999)//2000),min(n,((2*k+widen)*n)//2000)


def extremum(rows,total,order):
    # Each row is a cluster (six capacities and allowable row sum).
    # Take its cheapest mandatory detections. For the remaining total,
    # visit animals in increasing objective coefficient order. A per-row
    # limit bounds the extra slots available in each animal.
    mandatory=[0]*6
    more=[0]*6
    for cap,lo,hi in rows:
        for j in order:
            n=cap[j]
            a=min(n,lo)
            b=min(n,hi)
            mandatory[j]+=a
            more[j]+=b-a
            lo-=a
            hi-=b
            if hi==0:break
        assert lo==0
    remaining=total-sum(mandatory)
    for j in order:
        extra=min(remaining,more[j])
        mandatory[j]+=extra
        remaining-=extra
        if not remaining:break
    assert remaining==0 and sum(mandatory)==total
    return mandatory


def feasible(rows,free):
    first=max(a+c for _,a,b,c,d in rows)
    last=min(b+d for _,a,b,c,d in rows)
    for T in range(first,last+1):
        parts=[(k,max(a,T-d),min(b,T-c)) for k,a,b,c,d in rows]
        parts.append((free,0,sum(free)))
        if all(l<=h for _,l,h in parts) and sum(l for _,l,_ in parts)<=T<=sum(h for _,_,h in parts):
            yield parts,T


def build(sub,total,caps,widen):
    free=[sum(c[j] for c in caps.values()) for j in range(6)]
    rows=[]
    for tag,y,z in sub:
        k=caps[tag]
        count=sum(k)
        a,b=limits(count,y,widen)
        c,d=limits(total-count,z,widen)
        free=[t-n for t,n in zip(free,k)]
        rows.append((k,a,b,c,d))
    assert min(free)>=0
    return rows,free


def result(n,sub,caps,widen=1,extra=False):
    N=sum(n)
    x=sum(n[:3])
    y=sum(n[3:])
    scales={'pool':[-1/x]*3+[1/y]*3,'equal':[(1 if j>=3 else -1)/(3*n[j]) for j in range(6)]}
    if extra:
        for j in range(6):
            s=scales['equal'].copy()
            for i in range(6):
                if j//3==i//3:s[i]*=0 if j==i else 1.5
            scales['drop'+str(j+1)]=s
    orders={key:sorted(range(6),key=lambda j:w[j]) for key,w in scales.items()}
    # Both contrasts have negative weights for WT and positive for mutant.
    # An equal-weight-per-mouse optimum is also optimal for pooled direction.
    orders['pool']=orders['equal']
    rows,free=build(sub,N,caps,widen)
    answers=[]
    for parts,T in feasible(rows,free):
        u=dict(total=T)
        for direction in ['lo','hi']:
            visited={}
            for key,order in orders.items():
                path=tuple(order if direction=='lo' else order[::-1])
                if path not in visited:visited[path]=extremum(parts,T,path)
                numbers=visited[path]
                u[key+'_'+direction]=sum(a*b for a,b in zip(numbers,scales[key]))
                if key=='pool':
                    u['Q_'+direction]=sum(numbers[3:])
                    u['W_'+('hi' if direction=='lo' else 'lo')]=sum(numbers[:3])
        answers.append(u)
    if not answers:return dict(possible=False)
    out=dict(possible=True,total_low=answers[0]['total'],total_high=answers[-1]['total'])
    for key in answers[0]:
        if key=='total':continue
        fn=min if key.endswith('_lo')else max
        out[key]=fn(row[key] for row in answers)
    return out


def lp_check(n,parts,T):
    from scipy.optimize import linprog
    repeats=len(parts)
    h=np.repeat(np.eye(repeats),6,axis=1)
    edges=[v for k,lo,hi in parts for v in k]
    for v in [np.array([-1/sum(n[:3])]*3+[1/sum(n[3:])]*3),
              np.array([-1,-1,-1,1,1,1])/(3*np.array(n))]:
        for s in (-1,1):
            r=linprog(np.tile(v*s,repeats),A_eq=np.ones((1,6*repeats)),b_eq=[T],
                      A_ub=np.vstack([h,-h]),b_ub=[hi for k,lo,hi in parts]+[-lo for k,lo,hi in parts],
                      bounds=[(0,x) for x in edges],method='highs')
            pred=extremum(parts,T,np.argsort(v*s))
            assert r.success and abs(r.fun-np.dot(pred,v*s))<1e-9
            assert max(abs(r.x-np.rint(r.x)))<1e-8


def run(cache,out):
    out.mkdir(exist_ok=True,parents=True)
    x,b,_=allocation(cache)
    N,k,a=clusters.load(cache)
    caps={t:x.loc[t].to_list() for t in x.index}
    n=x.sum().to_list()
    assert sum(n)==N
    assert a[['label','gene']].duplicated().sum()==0
    grouped=a[['gene','label','pct.1','pct.2']].groupby('gene',sort=True)
    estimates=[];sensitivity=[];tests=0
    for g,tab in grouped:
        sub=list(tab.iloc[:,1:].itertuples(index=False,name=None))
        main=g in GENES
        v=result(n,sub,caps,1,main)
        estimates.append(dict(gene=g,clusters=len(tab),**v))
        if main:
            u=result(n,sub,caps,2,main)
            sensitivity.append(dict(gene=g,**u))
        if g in ('Eda2r','Sln','Uchl1','Map3k14','Ankrd1','B2m'):
            rows,free=build(sub,N,caps,1)
            for parts,T in feasible(rows,free):
                lp_check(n,parts,T)
                tests+=4
    print('LP checks',tests)
    d=pd.DataFrame(estimates)
    panel=d[d.gene.isin(GENES)].copy()
    forced=d.loc[(d.pool_lo>1e-10)|(d.pool_hi< -1e-10)|(d.equal_lo>1e-10)|(d.equal_hi< -1e-10)]
    forced.loc[:,~forced.columns.str.startswith('drop')].to_csv(out/'direction.csv',index=False,float_format='%.10g')
    print('equal weight directions')
    print(d.loc[(d.equal_lo>1e-10)|(d.equal_hi< -1e-10),['gene','equal_lo','equal_hi']].round(5).to_string(index=False))
    panel.to_csv(out/'panel_bounds.csv',index=False,float_format='%.10g')
    pd.DataFrame(sensitivity).to_csv(out/'wider_bounds.csv',index=False,float_format='%.10g')
    print('rows, genes and impossible',len(a),len(d),sum(~d.possible))
    for name in ['pool','equal']:
        print(name,'forced higher, lower',sum(d[name+'_lo']>1e-10),sum(d[name+'_hi']< -1e-10))
    cols='gene total_low total_high W_hi Q_lo Q_hi pool_lo pool_hi equal_lo equal_hi'.split()
    print(panel[panel.gene.isin(GENES[:15])][cols].round(6).to_string(index=False))
    print(panel[panel.gene.eq('Eda2r')].filter(regex='drop').round(5).to_string(index=False))
    print('Forced on panel',panel.loc[(panel.pool_lo>1e-10)|(panel.pool_hi< -1e-10),'gene'].tolist())


if __name__=='__main__':run(*map(Path,sys.argv[1:]))
