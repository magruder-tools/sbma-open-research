"""GSE352020 H09. Run with Python 3, NumPy and pandas. See README.md."""
from pathlib import Path
import sys, re, hashlib, itertools
from itertools import combinations
import numpy as np
import pandas as pd
import math

COUNTS='GSE352020_SBMA_raw_counts.csv.gz'
SHA='96d9a5135da901f410db75f280fc99d593cf5d80a716030fcaba3c11179ea21b'
TISSUES=['Head','Thorax']
GROUPS=['w1118','ARQ20','ARQ112','ARQ112-SUMO']
def read(root):
    path=root/COUNTS
    assert hashlib.sha256(path.read_bytes()).hexdigest()==SHA
    raw=pd.read_csv(path,index_col=0)
    assert raw.index.is_unique and raw.columns.is_unique and raw.shape[1]==40
    assert not raw.isna().any().any() and (raw>=0).all().all()
    meta={}
    for part in (root/'GSE352020.txt').read_text().split('^SAMPLE = ')[1:]:
        def field(p):
            return re.search(re.escape(p)+'([^\n]+)',part)[1].strip()
        tissue=field('!Sample_characteristics_ch1 = tissue: ')
        geno=field('!Sample_characteristics_ch1 = genotype: ')
        title=field('!Sample_title = ')
        col=field('!Sample_description = Column name in SBMA_raw_counts.csv: ')
        rep=int(title.split()[-1])
        assert title.split(', ')[:2]==[tissue,'CTRL' if geno=='w1118' else geno]
        label={'Head':'A104','Thorax':'B70'}[tissue]+('SUMO' if geno.endswith('SUMO') else geno)
        # Exactly one duplicated field. Keep all matrix columns distinct.
        if part.startswith('GSM10147649\n'):
            assert col=='A104ARQ112-1' and (tissue,geno,rep)==('Head','ARQ112-SUMO',1)
            col='A104SUMO-1'
        assert col==label+'-'+str(rep),(title,col)
        meta[tissue,geno,rep]=col
    assert len(meta)==40 and set(meta.values())==set(raw.columns)
    return {t:raw[[meta[t,g,i]for g in GROUPS for i in range(1,6)]] for t in TISSUES}

def transform(raw,method='cpm',threshold=1,offset=.5):
    y=raw.values.astype(float)
    l=y.sum(axis=0)/1e6
    cpm=y/l
    keep=cpm.mean(axis=1)>=threshold
    if method=='mr':
        pos=(y>0).all(axis=1)
        rat=y[pos]/np.exp(np.log(y[pos]).mean(axis=1))[:,None]
        norm=np.exp(np.median(np.log(rat),axis=0))
        l=norm*np.exp(np.mean(np.log(l/norm)))
    elif method=='uq':
        q=np.quantile(y[keep],.75,axis=0)
        l=q*np.exp(np.mean(np.log(l/q)))
    elif method=='clr':
        v=np.log2(cpm[keep]+offset)
        return v-v.mean(axis=0),raw.index[keep]
    else:assert method=='cpm'
    return np.log2(y[keep]/l+offset),raw.index[keep]

def sq(k,a,b,unbiased=True):
    def same(x):
        block=k[np.ix_(x,x)]
        if unbiased:return (block.sum()-np.trace(block))/(len(x)*(len(x)-1))
        return block.mean()
    return same(a)+same(b)-2*k[np.ix_(a,b)].mean()

W,Q,D,S=(list(range(i,i+5))for i in range(0,20,5))
def kernel(y):
    v=y-y.mean(axis=1,keepdims=True)
    return v.T@v

def measure(k,q=Q,d=D,s=S,correct=True):
    a,b,c=(sq(k,x,z,correct) for x,z in [(d,q),(s,q),(d,s)])
    # If a=||D-Q||^2, c=||D-S||^2, b=||S-Q||^2,
    # then (a+c-b)/2 estimates the scalar product (D-Q).(D-S).
    p=(a+c-b)/2
    frac=(a-b)/a if a>0 else np.nan
    return dict(dq=a,sq=b,ds=c,change=a-b,dot=p,projection=p/a if a>0 else np.nan,
        movement_cost=c/a if a>0 else np.nan,fraction=frac)

def perms(k,q=Q):
    obs=measure(k,q)
    pool=D+S
    out={}
    for mode,assign in [('all',combinations(pool,5)),('suffix',itertools.product(*zip(D,S)))]:
        u=[measure(k,q,list(d),sorted(set(pool)-set(d)))for d in assign]
        for stat in ['change','dot','ds']:
            z=np.array([r[stat] for r in u])
            out[mode+'_'+stat+'_pupper']=np.mean(z>=obs[stat]-1e-8)
            if stat=='change':out[mode+'_change_p2']=np.mean(abs(z)>=abs(obs[stat])-1e-8)
        out[mode+'_n']=len(u)
    return out

def omit(k,q=Q):
    u=[]
    for j in q+D+S:
        r=measure(k,[i for i in q if i!=j],[i for i in D if i!=j],[i for i in S if i!=j])
        u.append(r)
    return {stat+'_'+which:op([r[stat]for r in u])for stat in ['fraction','change','dq','projection']for which,op in [('min',np.min),('max',np.max)]}

def check(y,k):
    # Alternate unbiased calculation from means and sums of sample variances.
    for a,b in combinations([W,Q,D,S],2):
        m,n=y[:,a],y[:,b]
        v=np.sum((m.mean(axis=1)-n.mean(axis=1))**2)-np.var(m,axis=1,ddof=1).sum()/len(a)-np.var(n,axis=1,ddof=1).sum()/len(b)
        assert abs(v-sq(k,a,b))<1e-6

def run(root,out):
    out.mkdir(exist_ok=True,parents=True)
    res=[]
    for t,raw in read(root).items():
        for method,cut,offset in [('cpm',1,.5),('mr',1,.5),('uq',1,.5),('clr',1,.5),('cpm',5,.5),('cpm',10,.5),('cpm',1,2),('cpm',1,.1)]:
            y,idx=transform(raw,method,cut,offset)
            k=kernel(y)
            check(y,k)
            for qname,q in [('Q20',Q),('w1118',W)]:
                r=dict(tissue=t,reference=qname,n=len(y),method=method,threshold=cut,offset=offset)
                r.update(measure(k,q))
                r.update(perms(k,q))
                r.update(omit(k,q))
                if t=='Head':
                    for label,d,s in [('no_first',D[1:],S[1:]),('swap',[S[0]]+D[1:],[D[0]]+S[1:])]:
                        r.update({label+'_'+key:v for key,v in measure(k,q,d,s).items()})
                r.update({'naive_'+key:v for key,v in measure(k,q,correct=False).items()})
                r.update({'w_q':sq(k,W,Q),'d_w':sq(k,D,W),'s_w':sq(k,S,W)})
                res.append(r)
    df=pd.DataFrame(res)
    df.to_csv(out/'geometry.csv',index=False)
    print(df[(df.method=='cpm')&(df.threshold==1)&(df.offset==.5)].round(4).T.to_string())
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
