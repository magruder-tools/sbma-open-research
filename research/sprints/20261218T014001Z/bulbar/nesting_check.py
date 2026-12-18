#!/usr/bin/env python3
"""W09 optional fractional consistency check. Keep nesting.py alongside.
Python 3.10+, numpy and scipy. No individual observations. The main result
uses only arithmetic in nesting.py. This check adds assumptions on bins.
"""
from itertools import product
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix
from nesting import FULL, KEPT, BASE, LOW, BINS, sums

# K107 p.111. At baseline, remove 100 only.
UNDER100={'A':(97,19.48,25.961),'P':(96,17.71,25.298)}
# K101 p.60. Change cutoffs and counts.
CUTS=[13,7.5,-4,-15,10,4,-1.5,-5]
COUNTS={'A':[7,12,29,18,5,18,32,15],'P':[11,17,24,12,6,16,23,12]}


def fit(k,filtered=True,cutoffs=True):
    # Sensitivity assumption. Candidate level list from Banno et al. 2017
    # Methods. Use the average of any two allowed levels.
    grid={0,2,5,*range(10,101,10)}
    levels=sorted({.5*(a+b) for a,b in product(grid,repeat=2)})
    # K105 pp.15-16. Full D extrema, filtered X and Y maxima and D extrema.
    dm,dx=(-80,70) if k=='A' else (-85,48)
    fx,fy,fdm,fdx=(45,30,-30,25) if k=='A' else (35,35,-20,25)
    bins=[]
    for x,y in product(levels,repeat=2):
        if 45<x<50 or 90<x<100 or not dm<=y-x<=dx:
            continue
        if not filtered or x>=50 or y>=50:
            bins.append((x,y,0))
        elif x<=fx and y<=fy and fdm<=y-x<=fdx:
            bins.append((x,y,1))
    # Variables are nonnegative fractional mass on aggregate score bins.
    x,y,f=np.array(bins).T
    s=x*0+1
    d=y-x
    matrix=[]
    bounds=[]

    def constrain(a,lo,hi):
        matrix.extend((a*1.,a*(-1.)))
        bounds.extend((hi,-lo))

    def exact(a,n):
        constrain(a,n,n)

    def presence(a):
        constrain(a,1,FULL[k][0])

    def moments(w,u,row,j,loss=None):
        a,b=sums(row,j)
        if loss is not None:
            a=a-loss
            b=b-loss.square()
        constrain(w*u,a.lo,a.hi)
        constrain(w*u*u,b.lo,b.hi)

    def row(w,r):
        exact(w,r[0])
        for j,u in [(1,x),(3,y),(5,d)]:
            moments(w,u,r,j)

    row(s,FULL[k])
    exact(x>=50,15)
    for u,z in [(x,0),(x,100),(y,0),(y,100),(d,dm),(d,dx),(x,45),(x,90)]:
        presence(u==z)
    if filtered:
        row(f,KEPT[k])
        for u,z in [(x,0),(x,fx),(y,0),(y,fy),(d,fdm),(d,fdx)]:
            presence(f*(u==z))
    loss=None
    if k=='P':
        loss=sums(BASE[k])[0]-sums(FULL[k])[0]
        moments(s,x,BASE[k],1,loss)
    moments(x<50,x,LOW[k],1,loss)
    exact(x<100,FULL[k][0]-1)
    moments(x<100,x,UNDER100[k],1,loss)
    for w,r in zip([x<5,(x>=5)&(x<20),x>=20],BINS[k]):
        row(w,r)
    if cutoffs:
        for i,(threshold,count) in enumerate(zip(CUTS,COUNTS[k])):
            if i>=4 and not filtered:
                continue
            w=s if i<4 else f
            exact(w*(d>=threshold if threshold>0 else d<=threshold),count)

    # Requiring both a particular count and SD rounding interval is relaxed
    # to independent intervals for the sum and sum of squares. A feasible
    # fractional result is necessary under these rules, never sufficient.
    kwargs=dict(A_ub=csr_matrix(np.array(matrix)),b_ub=bounds,bounds=(0,None))
    result=linprog(np.zeros_like(d),method='highs',**kwargs)
    if not result.success and result.status!=2:
        result=linprog(np.zeros_like(d),method='highs-ipm',**kwargs)
    if not result.success:
        if result.status==2:
            return 'infeasible'
        return 'solver unresolved'
    if filtered:
        return 'fractionally feasible'
    endpoints=[]
    for sign in [1,-1]:
        res=linprog(sign*d*(x>=50),method='highs',**kwargs)
        if not res.success:
            return 'solver unresolved'
        endpoints.append(round(sign*res.fun/15,3))
    return f'fractional high D range {endpoints}'


if __name__=='__main__':
    for use_filtered in [True,False]:
        for k in 'AP':
            for counts in [False,True]:
                print('filtered constraints',use_filtered,'arm',k,'cutoffs',counts,
                      fit(k,use_filtered,counts))
