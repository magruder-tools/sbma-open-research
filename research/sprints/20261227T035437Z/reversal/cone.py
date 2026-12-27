"""Deterministic sample bounds. No assumptions about biological replicates or sampling noise.
Pass a directory with the two GSE305395 files named in counts.py.
"""
from pathlib import Path
from itertools import product
import sys
import numpy as np
import pandas as pd
from counts import read


def bounds(x, names, a, b, pools):
    """Extrema for every common positive-weight sum (nonnegative, not all zero)."""
    def v(g):
        assert (names==g).sum()==1
        return x[names==g,:].ravel()
    sn=v('Sln')
    p=np.array([v(i) for i in pools])
    assert p.min()>0 and sn.min()>0
    lo,hi=[],[]
    test_weights=np.random.default_rng(327).dirichlet(np.ones(len(pools)),size=256)
    test_weights/=p.mean(axis=1)
    for i,j in product(a,b):
        # For an individual pair the combined ratio of ratios is a convex average
        # of each single-denominator fold with weights proportional to w_k*p[k,i].
        folds=(sn[i]/sn[j])*(p[:,j]/p[:,i])
        lo.append(min(folds))
        hi.append(max(folds))
        observed=(sn[i]/(test_weights @ p[:,i]))/(sn[j]/(test_weights @ p[:,j]))
        assert np.allclose(observed,np.average(np.broadcast_to(folds,test_weights.shape),
                                             weights=test_weights*p[:,i],axis=1))
        assert observed.min()>=min(folds)-1e-10 and observed.max()<=max(folds)+1e-10
    return min(lo),max(hi)


def main(folder,out):
    names,x=read(folder)
    a,b,c=range(4),range(4,8),range(8,12)
    rows=[]
    for label,numerator,reference in [('mutant_WT',b,a),('treated_WT',c,a),('treated_mutant',c,b)]:
        for pools in [['Atp2a1'],['Atp2a2'],['Atp2a1','Atp2a2'],['Pln'],['Actn3']]:
            low,high=bounds(x,names,numerator,reference,pools)
            rows.append(dict(contrast=label,divisor='|'.join(pools),lower=low,upper=high,
                             factor_to_erosion=low**.25 if low>1 else np.nan))
    out.mkdir(exist_ok=True,parents=True)
    tab=pd.DataFrame(rows)
    tab.to_csv(out/'every_pair.csv',index=False,float_format='%.10g')
    print(tab[tab.divisor=='Atp2a1|Atp2a2'].round(4).to_string(index=False))


if __name__=='__main__':
    if not __debug__:raise ValueError('Run with assertions')
    main(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
