"""Common animal or line-level comparisons. Input units, never genes, are reassigned."""
from functools import lru_cache
from itertools import combinations
import numpy as np

@lru_cache(None)
def design(total,n1):
    assert 2<=n1<=total-2
    m=np.array([np.isin(np.arange(total),p) for p in combinations(range(total),n1)])
    return m/n1-~m/(total-n1)

def contrast(x,y):
    a,b=np.asarray(x,float),np.asarray(y,float)
    assert a.ndim==b.ndim==1 and np.isfinite(np.r_[a,b]).all()
    left=(a.sum()-a)/(len(a)-1)
    right=(b.sum()-b)/(len(b)-1)
    singles=np.r_[left-b.mean(),a.mean()-right]
    cross=left[:,None]-right
    pairs=a[:,None]-b
    value=a.mean()-b.mean()
    v=design(len(a)+len(b),len(a)) @ np.r_[a,b]
    assert abs(v[0]-value)<1.e-9
    return dict(log2_change=value,fold=2**value,
      omit_one_min=2**singles.min(),omit_one_max=2**singles.max(),
      omit_each_min=2**cross.min(),omit_each_max=2**cross.max(),
      higher=(pairs>1.e-10).sum(),lower=(pairs< -1.e-10).sum(),comparisons=pairs.size,
      higher_or_equal=(v>=value-1.e-10).sum(),lower_or_equal=(v<=value+1.e-10).sum(),allocations=len(v))

def program(a,b):
    assert a.ndim==b.ndim==2 and len(a)==len(b)>0
    dif=a.mean(1)-b.mean(1)
    n=len(dif)
    j=np.argmax(abs(dif));loo=(dif.sum()-dif)/(n-1) if n>1 else None
    d=contrast(a.mean(0),b.mean(0))
    r=dict(genes=n,gene_higher=(dif>1.e-10).sum(),gene_lower=(dif< -1.e-10).sum(),median_fold=2**np.median(dif))
    if n>1:
        r.update(drop_extreme=2**loo[j],omit_gene_min=2**loo.min(),omit_gene_max=2**loo.max())
    return {**r,**d}
