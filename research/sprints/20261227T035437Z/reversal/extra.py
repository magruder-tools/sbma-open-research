"""Adversarial profile mixtures, checking markers left out of the original fitting objective.
Uses the same inputs and weights as mixtures.py. Raw marker totals and detection status differ."""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from mixtures import cohorts,GENES


def profile(a,y,eps):
    # Rows are genes, first three rows the pumps and Sln. Last is Chrng.
    # Normalize to target units. Sum of an output row times weights gives target fraction.
    b=a.T/y[:,None]
    g=b[:-1]
    cost=b[-1]
    tol=np.broadcast_to(eps,g.shape[0])
    args=dict(A_ub=np.r_[g,-g],b_ub=np.r_[1+tol,tol-1])
    lo=linprog(cost,**args)
    if lo.status==2:
        return dict(feasible=False)
    assert lo.success
    # Dual feasibility and agreement give an independently verifiable lower bound.
    u=lo.ineqlin.marginals
    dual=u @ args['A_ub']
    assert np.max(dual-cost)<1e-6 and u.max()<=1e-7
    assert np.isclose(lo.fun,u @ args['b_ub'],rtol=1e-6,atol=1e-7)
    assert np.all(abs(g @ lo.x-1)<=tol+1e-6)
    hi=linprog(-cost,**args)
    assert hi.success or hi.status==3
    maximum=-hi.fun if hi.success else np.inf
    return dict(feasible=True,min_Chrng=lo.fun*y[-1],max_Chrng=maximum*y[-1],min_fold=lo.fun,
                can_match=bool(lo.fun<=1+1e-7 and maximum>=1-1e-7),
                dual='|'.join(f'{x:.10g}' for x in u[:len(g)]-u[len(g):]))


def main(folder,out):
    w,mutants,rules=cohorts(folder)
    rows=[]
    sums=[]
    for name,keys in rules.items():
        if name in ['mouse','myosin_junction','myosin_repair']:continue
        fields=GENES+['Chrng','Ankrd1','umi','Acta1']
        ref=w.groupby(['mouse']+keys).agg(n=('umi','size'),**{k:(k,'sum') for k in fields}).reset_index()
        ref['source']=name
        sums.append(ref)
        for z in mutants:
            mouse=z.mouse.iloc[0]
            for minimum in [1,20]:
                for eps in [0.,.10,.25]:
                    for extra in [[],['umi']]:
                        cols=GENES+extra+['Chrng']
                        a=ref.loc[ref.n>=minimum,cols].to_numpy(float)
                        t=z[cols].sum().to_numpy(float)
                        rows.append(dict(source=name,min_size=minimum,mouse=mouse,tolerance=eps,
                                         total_UMI=bool(extra),observed_Chrng=t[-1],
                                         **profile(a,t,eps)))
    frame=pd.DataFrame(rows)
    out.mkdir(exist_ok=True,parents=True)
    frame.to_csv(out/'extra.csv',index=False,float_format='%.10g')
    pd.concat(sums,ignore_index=True).to_csv(out/'ref_profiles.csv',index=False,float_format='%.10g')
    for eps in [0.,.25]:
        b=frame[(frame.min_size==1)&(frame.tolerance==eps)&~frame.total_UMI]
        print(eps,b.pivot(index='source',columns='mouse',values='min_fold').round(3))


if __name__=='__main__':
    if not __debug__:raise ValueError('Keep assertions')
    main(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name('results'))
