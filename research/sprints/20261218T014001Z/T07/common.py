"""Shared functions for the SBMA walking audits. Only aggregate results leave
the analysis. Do not log or redistribute the workbook or row-level values.
Requires Python 3.10+, NumPy, SciPy, openpyxl.
"""
import hashlib
from io import BytesIO
from itertools import islice, permutations
from math import factorial
from pathlib import Path
from types import SimpleNamespace as NS
from urllib.request import urlopen

import numpy as np
import scipy.stats as st
from openpyxl import load_workbook
from scipy.optimize import minimize_scalar

SOURCES = ('https://journals.plos.org/digitalhealth/article/file?type=supplementary'
           '&id=info:doi/10.1371/journal.pdig.0001416.s001',
           'https://pmc-oa-opendata.s3.amazonaws.com/PMC13170876.1/pdig.0001416.s001.xlsx')
DIGEST = '47908daaac14c9ce687d44efbbfdeb5c2dda9d077beb8420fdbfe3ef1ebde1ee'


def load(file=None):
    if file:
        raw = Path(file).read_bytes()
    else:
        for url in SOURCES:
            try:
                with urlopen(url,timeout=60) as f:
                    raw=f.read()
                break
            except OSError:
                continue
        else:
            raise OSError('Use --workbook with a local copy of the cited supplementary file.')
    if hashlib.sha256(raw).hexdigest()!=DIGEST:
        raise ValueError('Workbook digest changed. Check the version and columns before comparing results.')
    sheet=load_workbook(BytesIO(raw),read_only=True,data_only=False)['Sheet1']
    for rowid,cells in enumerate(sheet.iter_rows(min_row=2),2):
        for j,u,v in [(12,'K','L'),(21,'T','U'),(24,'W','X'),(30,'AC','AD')]:
            if cells[j].data_type=='f':
                assert cells[j].value==f'=AVERAGE({u}{rowid}:{v}{rowid})'
    sheet=load_workbook(BytesIO(raw),read_only=True,data_only=True)['Sheet1']
    assert 'Stance' in sheet['Y1'].value and 'Distance Walked' in sheet['AF1'].value
    rec={}
    for row in sheet.iter_rows(min_row=2,values_only=True):
        person,t=row[:2]
        assert t in (1,2,3) and t not in rec.setdefault(person,{})
        cols=[float(v) if isinstance(v,(int,float)) else np.nan for v in row]
        assert row[7] in ('Yes','No')
        cols[7]=float(row[7]=='Yes')
        rec[person][t]=cols
    assert len(rec)==10 and all(set(values)=={1,2,3} for values in rec.values())
    D=np.asarray([values[t] for values in rec.values() for t in (1,2,3)])
    g=np.repeat(np.arange(len(rec)),3)
    t=np.tile(np.arange(3),len(rec))
    v=NS(group=g,visit=t,design=np.eye(3)[t],frs=D[:,5],aid=D[:,7],cad=D[:,12],
         cycle=D[:,15],speed=D[:,18],ds=D[:,21],stance=D[:,24],stride=D[:,30],
         wheel=D[:,31],sv95=D[:,33],tug=D[:,35],turn=D[:,41],velocity=D[:,42])
    assert np.all(np.ptp(v.aid.reshape(-1,3),axis=1)==0)
    v.baseline=part(v.frs,0)[g]
    v.proj=3*v.cad*v.stride
    v.bilateral=1.5*(D[:,10]*D[:,28]+D[:,11]*D[:,29])
    v.discrepancy=v.ds-2*v.stance+100
    v.flag=abs(v.discrepancy)>1   # exploratory, see the full separation in reported output
    v.copy_match=(D[:,19]==D[:,22])&(D[:,20]==D[:,23])&(v.ds==v.stance)
    v.max_formula_error=max(np.nanmax(abs(D[:,j]-(D[:,j-2]+D[:,j-1])/2))
                            for j in [12,21,24,30])
    v.proxy=np.where(v.flag,(100+v.ds)/2,v.stance)
    v.screen=np.where(v.flag,np.nan,v.stance)
    assert np.isfinite(v.wheel+v.stance).sum()==27
    return v


def part(x,visit):
    return np.asarray(x)[visit::3]


def change(x):
    return part(x,2)-part(x,0)


def timesummary(x):
    z=x[np.isfinite(x)]
    return len(z),z.mean(),z.std(ddof=1)/np.sqrt(len(z))


def summary(x):
    z=x[np.isfinite(x)]
    n,m,se=timesummary(z)
    h=st.t.ppf(.975,n-1)*se
    return n,m,z.std(ddof=1),m-h,m+h


def paired(x,y):
    ok=np.isfinite(x+y)
    return x[ok],y[ok]


def assoc(x,y):
    x,y=paired(x,y)
    return (len(x),np.corrcoef(x,y)[0,1],st.spearmanr(x,y).statistic,
            np.polyfit(x,y,1)[0])


def partial(x,y,z):
    ok=np.isfinite(x+y+z)
    X=np.column_stack([np.ones(len(z)),z])[ok]
    M=np.eye(sum(ok))-X @ np.linalg.pinv(X)
    return np.corrcoef(M @ x[ok],M @ y[ok])[0,1]


def exact_permutation(xs,y,rank=False):
    """Exact conditional two-sided random pairing, absolute correlation.
    Columns in xs form a small sensitivity family if more than one.
    The tested target is the first column.
    """
    X=np.asarray(xs,dtype=float).copy()
    if X.ndim==1:
        X=X[:,None]
    y=y.copy()
    assert len(y)<=9 and np.isfinite(X).all() and np.isfinite(y).all()
    if rank:
        X=st.rankdata(X,axis=0)
        y=st.rankdata(y)
    X-=X.mean(axis=0)
    X/=np.linalg.norm(X,axis=0)
    y-=y.mean()
    y/=np.linalg.norm(y)
    obs=(y @ X)[0]
    pool=permutations(range(len(y)))
    hits=0
    while True:
        chunk=list(islice(pool,10000))
        if not chunk:
            break
        z=np.abs(y[np.asarray(chunk)] @ X)
        hits+=int(np.sum(z.max(axis=1)>=abs(obs)-1e-12))
    den=factorial(len(y))
    return obs,hits,den,hits/den


def reml(y,X,g):
    """Gaussian random intercept, restricted likelihood.
    V = variance_residual * (I + a ZZ'). Profile out the first scalar
    and optimize over a >= 0. Fixed-effect SEs treat fitted a as known.
    """
    ok=np.isfinite(y)&np.isfinite(X).all(axis=1)
    y,X,g=y[ok],X[ok,:],g[ok]
    n,k=X.shape
    assert np.linalg.matrix_rank(X)==k
    Z=np.column_stack([g==h for h in np.unique(g)]).astype(float)
    counts=Z.sum(axis=0)
    def profile(a):
        W=np.eye(n)-(Z*(a/(1+a*counts))) @ Z.T
        G=X.T @ W @ X
        beta=np.linalg.solve(G,X.T @ W @ y)
        err=y-X @ beta
        s2=err @ W @ err/(n-k)
        dev=np.log1p(a*counts).sum()+np.linalg.slogdet(G)[1]+(n-k)*np.log(s2)
        return dev,beta,np.linalg.inv(G)*s2
    opt=minimize_scalar(lambda x: profile(np.exp(x))[0],bounds=(-18,18),
                        method='bounded',options={'xatol':1e-9})
    assert opt.success and opt.x<17.95
    a=np.exp(opt.x) if opt.fun<profile(0.)[0] else 0.
    _,beta,cov=profile(a)
    return NS(n=n,subjects=len(counts),ratio=a,b=beta,V=cov,se=np.sqrt(cov.diagonal()))


def visit_fit(y,v):
    m=reml(y,v.design,v.group)
    L=np.array([[-1,1,0],[-1,0,1]])
    q=L @ m.b
    F=q @ np.linalg.solve(L @ m.V @ L.T,q)/2
    df=m.n-m.subjects-2
    return F,df,st.f.sf(F,2,df)


def interaction_fit(x,v,exclude=None):
    # Published order of the visit-by-metric interactions, year then six months.
    h=v.visit==2
    j=v.visit==1
    X=np.column_stack([np.ones(len(x)),x,h,j,x*h,x*j])
    sel=v.group!=exclude if exclude is not None else np.ones(len(x),bool)
    return reml(v.wheel[sel],X[sel],v.group[sel])


def line(*values):
    print(' | '.join(f'{v:.6f}' if isinstance(v,(float,np.floating)) else str(v)
                     for v in values))
