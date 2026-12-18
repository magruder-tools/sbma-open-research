"""P59g. Infer feasible mouse counts using public rounded summaries only."""
from pathlib import Path
from fractions import Fraction as F
from math import lcm,gcd,ceil,floor
import pandas as pd
import numpy as np
import sys,itertools
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'muscle'))
from acquire import get


def triples(n,mean,tol=F(1,2000000000)):
    n=list(map(int,n));h=3*lcm(*n)
    a,b,c=[h//(3*x) for x in n]
    m=F(str(mean))
    lo=ceil((m-tol)*h)
    hi=floor((m+tol)*h)
    # a i + b j + c k = s. First solve for i modulo gcd(b,c).
    g=gcd(b,c)
    assert gcd(g,a)==1
    for s in range(lo,hi+1):
        for i in range((s*pow(a,-1,g))%g,n[0]+1,g):
            t=(s-a*i)//g
            if t<0:continue
            r=c//g
            for j in range((t*pow(b//g,-1,r))%r,n[1]+1,r):
                k=(s-i*a-j*b)//c
                if 0<=k<=n[2]:
                    assert a*i+b*j+c*k==s
                    assert abs((F(i,n[0])+F(j,n[1])+F(k,n[2]))/3-m)<=tol
                    yield i,j,k


def get_tables(cache):
    a=pd.read_excel(get('nuc1',cache));b=pd.read_excel(get('nuc2',cache))
    assert a.iloc[:,0].tolist()==[f'{g}_{i}' for g in ['WT','113Q'] for i in [1,2,3]]
    n=a['Number of nuclei'].to_numpy(int)
    assert n.sum()==27216
    b=b.set_index('BaselineProp.clusters')
    counts=np.rint(b['BaselineProp.Freq']*n.sum()).astype(int)
    assert (abs(b['BaselineProp.Freq']-counts/n.sum())<=5.0001e-10).all()
    return n,b,counts


def candidates(n,b,total,tol):
    pairs={}
    logs=[]
    for lab,q in b.iterrows():
        v=list(triples(n[:3],q['PropMean.WT'],tol))
        r=list(triples(n[3:],q['PropMean.AR113Q'],tol))
        lookup={}
        for y in r:lookup.setdefault(sum(y),[]).append(y)
        pairs[lab]=[x+y for x in v for y in lookup.get(total.loc[lab]-sum(x),[])]
        logs.append([lab,total.loc[lab],len(v),len(r),len(pairs[lab])])
    return pairs,pd.DataFrame(logs,columns=['cluster','total','WT_choices','mutant_choices','pairs'])



def allocation(cache):
    n,b,tot=get_tables(cache)
    pairs,log=candidates(n,b,tot,F(1,2*10**9))
    assert (log.pairs==1).all()
    x=pd.DataFrame([v[0] for v in pairs.values()],index=list(pairs),
                   columns=['W1','W2','W3','Q1','Q2','Q3'],dtype=int)
    assert x.index.equals(b.index)
    assert np.array_equal(x.sum(axis=0).to_numpy(),n)
    assert x.sum(axis=1).eq(tot).all()
    frac=x/n
    rr=frac.iloc[:,:3].mean(axis=1)/frac.iloc[:,3:].mean(axis=1)
    assert np.allclose(rr,b.PropRatio,rtol=5.1e-10,atol=5.1e-10)
    return x,b,log


def describe(x):
    f=x/x.sum(axis=0)
    rows=[]
    for name,z in f.iterrows():
        a,b=z.iloc[:3].to_numpy(),z.iloc[3:].to_numpy()
        delta=b.mean()-a.mean()
        null=np.array([(z.iloc[list(g)].sum()*2-z.sum())/3 for g in itertools.combinations(range(6),3)])
        assert np.isclose(null.max(),-null.min())
        drops=[b.mean()-np.delete(a,i).mean() for i in range(3)]
        drops+=[np.delete(b,i).mean()-a.mean() for i in range(3)]
        r=x.loc[name]
        wa,qa=r.iloc[:3],r.iloc[3:]
        rows.append(dict(cluster=name,WT=wa.sum(),mutant=qa.sum(),max_share_Q=qa.max()/qa.sum(),
                         mean_W=a.mean(),mean_Q=b.mean(),min_W=a.min(),max_W=a.max(),
                         min_Q=b.min(),max_Q=b.max(),change=delta,omit_min=min(drops),omit_max=max(drops),
                         randomization=np.mean(abs(null)>=abs(delta)-1e-12)))
    return pd.DataFrame(rows)


def tails(x,b,log,cache,out):
    n=x.sum().to_numpy()
    for label,number in [('twice',10**9),('tenfold',2*10**8),('hundredfold',2*10**7)]:
        p,d=candidates(n,b,x.sum(axis=1),F(1,number))
        log['pairs_'+label]=d.pairs
        assert (d.pairs>=1).all()
    log.to_csv(out/'search.csv',index=False)
    print(log.to_string(index=False))
    z=describe(x)
    z.to_csv(out/'allocation_summary.csv',index=False,float_format='%.10g')
    print(z[z.cluster.isin(['113Q-myo','MTJ','NMJ','Ckm-hi','Schwann'])].round(5).to_string(index=False))


if __name__=='__main__':
    cache,out=map(Path,sys.argv[1:])
    out.mkdir(exist_ok=True,parents=True)
    x,b,log=allocation(cache)
    x.to_csv(out/'inferred_counts.csv',index_label='cluster')
    tails(x,b,log,cache,out)
