"""GSE305395. Reconstruct GEO labels. Compare two library scalings and log ratios.
Usage: python counts.py [directory holding the 2 files below] [output directory]
Use Python 3.12, numpy, scipy and pandas. Run without -O.
"""
from pathlib import Path
from itertools import product
import gzip
import re
import hashlib
import sys
import numpy as np
import pandas as pd
from scipy.stats import t

HASHES={
    'GSE305395_07587-ZY_gene_expected_count.csv.gz':'06a817a63978a221a7400816434c06f21a8918f6ee0961e9003cdf483347ae55',
    'GSE305395_family.soft.gz':'d6855e1cdb9ea75f2863a04b69a57dfb62671ec6ab3aca2319bf4af6ad0c2fec'}
GENES='Ar Eda2r Sln Atp2a1 Actn3 Stom Myog Chrnb1 Nfkb2 Atp2a2 Pln'.split()
PAIRS=['Sln/Atp2a1','Sln/Atp2a2','Sln/Actn3','Atp2a1/Actn3','Sln/Pln']


def read(folder):
    c,s=[folder/k for k in HASHES]
    for p in [c,s]:
        assert hashlib.sha256(p.read_bytes()).hexdigest()==HASHES[p.name]
    titles={}
    with gzip.open(s,'rt') as f:
        for entry in f.read().split('^SAMPLE = ')[1:]:
            k=re.search(r'!Sample_title = 52w-(\w+)',entry)
            if k:
                name=k.group(1)
                assert name not in titles and 'tissue: Tibialis anterior' in entry
                titles[name]=re.search(r'Library name: (\S+)',entry).group(1)
    cols=[titles[g+str(i)] for g in ['WT','AR113Q','ASO'] for i in range(1,5)]
    a=pd.read_csv(c,keep_default_na=False,low_memory=False)
    assert set(cols)==set(a.columns[4:]) and len(set(cols))==len(titles)==12
    return a.external_gene_name.to_numpy(),a[cols].to_numpy(dtype=float)


def factors(x):
    a=x[(x>0).all(axis=1)]
    ref=np.exp(np.log(a).mean(axis=1))
    mr=np.median(a/ref[:,None],axis=0)
    return {'MR':mr, 'CPM':x.sum(axis=0)/1e6}


def measure(x):
    """x has rows = outcomes, columns = mice. Log2 scale throughout."""
    y=x.reshape(len(x),3,-1)
    m=y.mean(axis=2)
    v=y.var(axis=2,ddof=1)/y.shape[2]
    d=m[:,1]-m[:,0]
    shift=m[:,2]-m[:,1]
    result=dict(D=d,T=shift,residual=d+shift,fold_vs_WT=2**(d+shift),
                towards=-shift/d,closed=1-abs((d+shift)/d))
    for q,tag in [(.5,'half'),(1.,'whole')]:
        weights=np.array([-q,q-1.,1.])
        w=v*weights**2
        df=w.sum(axis=1)**2/(w**2).sum(axis=1)*(y.shape[2]-1)
        se=np.sqrt(w.sum(axis=1))
        e=m @ weights
        assert np.allclose(e,shift+q*d)
        r=t.ppf(.95,df)*se
        result.update({tag+'_est':e,tag+'_se':se,tag+'_df':df,tag+'_L':e-r,tag+'_U':e+r})
    return pd.DataFrame(result)


def main(folder,out):
    labels,x=read(folder)
    assert np.isfinite(x).all() and x.min()>=0
    assert all(np.sum(labels==g)==1 for g in GENES)
    ids=[np.flatnonzero(labels==g)[0] for g in GENES]
    assert x[ids].min()>0
    def analyze(keep):
        sub=x[:,keep]
        targets=np.log2(sub[ids])
        blocks=[]
        for method,f in factors(sub).items():
            z=targets-np.log2(f)
            single=measure(z)
            single['RNA']=GENES
            single['scale']=method
            blocks.append(single)
            ratios=np.stack([z[GENES.index(i)]-z[GENES.index(j)] for i,j in
                             (pair.split('/') for pair in PAIRS)])
            if method=='MR':
                ref=ratios
            else:
                assert np.allclose(ratios,ref,rtol=1e-10,atol=1e-10)
        pairs=measure(ref)
        pairs['RNA']=PAIRS
        pairs['scale']='within'
        blocks.append(pairs)
        return pd.concat(blocks).set_index(['RNA','scale'])
    full=analyze(np.ones(12,dtype=bool))
    dropped=pd.concat([analyze(~np.isin(np.arange(12),np.array(ix)+np.array([0,4,8])))
                        for ix in product(range(4),repeat=3)])
    assert len(dropped)==64*len(full)
    vals=dropped.groupby(level=[0,1])
    fields=['D','T','residual','fold_vs_WT','closed','half_L','half_U','half_df']
    small=full.join(vals[fields].min().add_prefix('min64_')).join(vals[fields].max().add_prefix('max64_'))
    out.mkdir(exist_ok=True,parents=True)
    small.to_csv(out/'mice.csv',float_format='%.10g')
    print(small.loc[['Eda2r','Atp2a1','Sln','Sln/Atp2a1','Atp2a1/Actn3','Sln/Atp2a2']][
        ['D','T','fold_vs_WT','closed','half_L','half_U','min64_closed','max64_closed']].round(3))


if __name__=='__main__':
    if not __debug__:raise ValueError('Run with assertions')
    main(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
