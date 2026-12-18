"""Public sources and simple unpaired calculations for the SBMA measurement audit."""
from pathlib import Path
import argparse, hashlib, itertools, json, math, shutil, urllib.request
import numpy as np
from scipy import stats
import pandas as pd
FILES = {
    's008.pdf': '7dcc1c9c9bae9c28873495f2714e193714f223d3be1b9e79aad69f7d0ad8dda9',
    's010.xlsx':'33f3895157bf71834c078b7f483f74f2fe93d72ddedfc4f5a4190d55706a4568',
    's011.xlsx':'2dbd0f83ec3f249115de49c14f473bd048b68e35f9159d72de2edb243a95ba49',
    's017.xlsx':'fb2d6040aa2c033c43b56c5ebfc2caf6eb358a1317db8064db5dae7963a83186',
}
BASE='https://pmc-oa-opendata.s3.amazonaws.com/PMC12578385.1/'
def args(extra=None):
    q=argparse.ArgumentParser()
    q.add_argument('--inputs',type=Path,default=Path('inputs'))
    q.add_argument('--out',type=Path,default=Path('results'))
    if extra: extra(q)
    a=q.parse_args()
    for p in [a.inputs,a.out]:p.mkdir(parents=True,exist_ok=True)
    return a
def source(a,suffix):
    name='jci-135-182955-'+suffix
    f=a.inputs/name
    if not f.exists():
        with urllib.request.urlopen(BASE+name,timeout=180) as r,f.with_suffix('.part').open('wb') as w:
            shutil.copyfileobj(r,w)
        f.with_suffix('.part').replace(f)
    if hashlib.sha256(f.read_bytes()).hexdigest()!=FILES[suffix]:
        raise ValueError(f'Unexpected version of {name}. Check published data before continuing.')
    return f
def src_table(a):
    return pd.read_excel(source(a,'s017.xlsx'),sheet_name=None,header=None)
def arr(w,s):
    return [x.dropna().to_numpy(dtype=float) for _,x in w['Fig. '+s].iloc[2:].items()]
def perm(x,y):
    """All variable label assignments with equal prior weight, absolute difference of means."""
    x,y=np.asarray(x,float),np.asarray(y,float)
    n,m=len(x),len(y);a=np.r_[x,y];s=a.sum();d=abs(x.mean()-y.mean())
    count=0
    for subset in itertools.combinations(range(n+m),n):
        u=sum(a[k] for k in subset)
        count+=abs(u/n-(s-u)/m)>=d-1e-10
    return count/math.comb(n+m,n)
def diff(x,y):
    x,y=np.asarray(x,float),np.asarray(y,float)
    t=stats.ttest_ind(x,y,equal_var=False)
    lo,hi=t.confidence_interval()
    return dict(n_x=len(x),n_y=len(y),mean_x=x.mean(),mean_y=y.mean(),
                sd_x=x.std(ddof=1),sd_y=y.std(ddof=1),diff=x.mean()-y.mean(),
                welch_lo=lo,welch_hi=hi,welch_p=t.pvalue,abs_perm_p=perm(x,y),
                advantage_ties_half=((x[:,None]>y).sum()+.5*(x[:,None]==y).sum())/(len(x)*len(y)))
def write(a,name,rows):
    pd.DataFrame(rows).to_csv(a.out/(name+'.tsv'),sep='\t',index=False,float_format='%.10g')
def savejson(a,name,obj):
    with open(a.out/(name+'.json'),'w') as f:
        json.dump(obj,f,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
        print(file=f)
