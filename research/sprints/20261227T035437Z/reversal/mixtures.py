"""Test if reweighting reference groups can reproduce the three mutant nuclear totals.
Aggregates are sums of observed counts. All constraints are descriptive. Same CLI as nuclei.py."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from nuclei import samples

GENES=['Atp2a1','Atp2a2','Sln']


def solve(r,t):
    """Match both pump totals by nonnegative weights, maximize Sln, verify by LP dual."""
    a=r[:,:2].T
    ans=linprog(-r[:,2], A_eq=a, b_eq=t[:2], bounds=(0,None),method='highs')
    if ans.status==2:
        return dict(status='unmatched pumps')
    if ans.status==3:
        return dict(status='no finite bound')
    if not ans.success:
        # Presolve may conflate unbounded and infeasible in degenerate cases.
        raise ValueError(ans.message)
    assert np.allclose(a @ ans.x,t[:2],rtol=1e-7)
    dual=-ans.eqlin.marginals
    assert (dual @ a >= r[:,2]-1e-6).all() and np.isclose(dual @ t[:2],-ans.fun)
    lower=linprog(r[:,2],A_eq=a,b_eq=t[:2],bounds=(0,None),method='highs')
    assert lower.success
    return dict(status='finite',max_Sln=-ans.fun,min_Sln=lower.fun,ratio_to_max=t[2]/(-ans.fun),
                dual_A=dual[0],dual_B=dual[1],fits=bool(lower.fun-1e-7<=t[2]<=-ans.fun+1e-7))


def amplification(x,t):
    """Minimum possible span of weights to match both Sln/pump ratios.

    The two weights of nuclei with identical observed triples can be replaced by
    their mean. Compress them. Scale smallest weight to one. Unknowns are 1+z_j,
    where 0<=z_j<=u. For two balance constraints, z feasible iff the target lies
    in the 2-D sum of intervals [0,u*d_j]. We also check with a direct LP.
    """
    from scipy.sparse import eye, csr_matrix, hstack
    groups,counts=np.unique(x,axis=0,return_counts=True)
    r=groups*counts[:,None]
    d=r[:,:2]*t[2]-r[:,2,None]*t[:2]
    d=d[np.any(d!=0,axis=1)]
    n=len(d)
    d=d/np.max(abs(d),axis=0)
    target=-d.sum(axis=0)
    lp=linprog(np.r_[np.zeros(n),1.],A_ub=hstack([eye(n),csr_matrix(-np.ones((n,1)))]),
               b_ub=np.zeros(n),A_eq=np.column_stack((d.T,np.zeros(2))),
               b_eq=target,bounds=(0,None),method='highs')
    assert lp.success
    assert np.allclose(d.T @ lp.x[:-1],target,rtol=1e-6)
    # Intersection of the supporting half-spaces perpendicular to generators.
    perp=np.column_stack((-d[:,1],d[:,0]))
    s=np.vstack([perp,-perp])
    support=np.maximum(s @ d.T,0).sum(axis=1)
    demand=s @ target
    assert np.all(demand[support<1e-12]<=1e-8)
    take=support>1e-12
    span=max(0,np.max(demand[take]/support[take]))
    assert np.isclose(span,lp.fun,rtol=1e-6)
    return 1+span


def cohorts(folder):
    src=[]
    for mouse,z,ok,base in samples(folder):
        sub=z.loc[ok&base].copy()
        sub['mouse']=mouse
        src.append(sub)
    w=pd.concat(src[:3],ignore_index=True)
    # These are deliberately increasingly flexible references, excluding Sln and both pumps.
    rules={'mouse':[], 'myosin':['subtype'],'myosin_Chrng':['subtype','Chrng'],
           'myosin_Ankrd1':['subtype','Ankrd1'],'myosin_junction':['subtype','junction'],
           'myosin_repair':['subtype','repair'],'myosin_depth':['subtype','depth_bin'],
           'combined':['subtype','Chrng','Ankrd1','junction','repair']}
    w['junction']=w.Col22a1+w.Chrne
    w['repair']=w.Myog+w.Scn5a+w.Runx1
    for k in ['Chrng','Ankrd1','junction','repair']:
        w[k+'_det']=(w[k]>0).astype(int)
    rules={label:[s if s in ['subtype','depth_bin'] else s+'_det' for s in v]
           for label,v in rules.items()}
    w['depth_bin']=np.floor(2*np.log2(w.umi-w[GENES].sum(axis=1)))
    return w,src[3:],rules


def main(folder,out):
    w,mutants,rules=cohorts(folder)
    targets=[(z.mouse.iloc[0],z[GENES].sum().to_numpy(dtype=float)) for z in mutants]
    rows=[]
    for name,labels in rules.items():
        a=w.groupby(['mouse']+labels).agg(n=('umi','size'),**{k:(k,'sum') for k in GENES})
        for minimum in [1,20,50]:
            r=a[a.n>=minimum]
            for mouse,t in targets:
                rows.append(dict(source=name,min_size=minimum,reference_cells=r.n.sum(),
                                 bins=len(r),mouse=mouse,actual_Sln=t[2],**solve(r[GENES].to_numpy(float),t)))
    out.mkdir(exist_ok=True,parents=True)
    b=pd.DataFrame(rows)
    b.to_csv(out/'mixtures.csv',index=False,float_format='%.10g')
    print(b[b.min_size==1].pivot(index='source',columns='mouse',values='ratio_to_max').round(3))
    spans=[]
    for label,subset in [('all',w),('WT2',w[w.mouse=='WT2']),('other_WT',w[w.mouse!='WT2'])]:
        for mouse,t in targets:
            spans.append(dict(reference=label,mouse=mouse,minimum_span=amplification(subset[GENES].to_numpy(dtype=float),t)))
    table=pd.DataFrame(spans)
    table.to_csv(out/'weight_span.csv',index=False,float_format='%.10g')
    print(table.pivot(index='reference',columns='mouse',values='minimum_span').round(2))


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions')
    main(Path(sys.argv[1]),Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
