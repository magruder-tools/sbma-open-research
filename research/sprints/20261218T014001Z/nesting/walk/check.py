"""R04c. Label control, alternative overlap and simulation of geometry."""
import sys,math,csv
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from walk import load,permitted,bound,S2,ROOT


def synthetic():
    # Independent Gaussian columns, then add correlations of both signs.
    # Four columns are H, P, walk, and an unrelated noise vector.
    rng=np.random.default_rng(20261218)
    n=10000
    x=rng.standard_normal((n,18,4))
    x[:,:,1:3]+=x[:,:,:1]*rng.uniform(-2,2,(n,1,2))
    x[:,:,2]+=x[:,:,1]*rng.uniform(-1,1,(n,1))
    def gram(x):
        a=x-x.mean(axis=1,keepdims=True)
        s=np.linalg.norm(a,axis=1)
        z=a/s[:,None,:]
        return z.transpose(0,2,1) @ z,s[:,0]**2
    full,V=gram(x)
    b,B=gram(x[:,:17,:])
    _,A=gram(x[:,1:,:])
    _,K=gram(x[:,1:17,:])
    loss=1-K/A*(1-1/17**2)
    assert (B/V>=1-loss-1e-12).all()
    for j in (1,2):
        assert (full[:,0,j]**2<=loss+(1-loss)*b[:,0,j]**2+1e-12).all()
    for mat,sub,f in zip(full,b,loss):
        u,v,r=mat[0,1],mat[0,2],mat[1,2]
        c=(r-u*v)/math.sqrt((1-u*u)*(1-v*v))
        lo,hi=permitted(r,c,bound(sub[0,1],0,f))
        assert lo<=abs(v)<=hi
    print(n,'synthetic geometry checks passed')


def main(path):
    synthetic()
    z,w,d=load(path)
    def bylabel(column,s):
        return [bound(x,e,s) for x,e in zip(z[column],z[column+'_err'])]
    def span(s,selector):
        limits=bylabel('lab',s)
        if selector=='best_label':
            limits=[max(limits)]*len(limits)
        lims=[permitted(r,c,u) for r,c,u in zip(z.r,z.C,limits)]
        v=bound(w,d,s)
        return max(a for a,b in lims),min(v,min(b for a,b in lims))
    for selector in ['matched','best_label']:
        low,high=span(S2,selector)
        print(selector,'R04',low,high)
        def gap(s):
            a,b=span(s,selector)
            return a-b
        print(selector,'loss required for relaxed equations',brentq(gap,0,1))
    out=[]
    for col in ['lab','item']:
        upper=bylabel(col,S2)
        v=bound(w,d,S2)
        ranges=np.array([[permitted(r,c,u) for u in upper] for r,c in zip(z.r,z.C)])
        valid=(ranges[:,:,0]<=np.minimum(ranges[:,:,1],v))
        for i,(name,row) in enumerate(z.iterrows()):
            out.append(dict(column=col,protein=name,row=row['row'],r=row.r,
               partial=row.C,bound=upper[i],min_walk=ranges[i,i,0],
               max_walk=min(v,ranges[i,i,1]),fits=bool(valid[i,i]),
               fits_with_any_label=int(valid[i].sum())))
        print(col,'matched fitting',np.trace(valid),'expected under shuffle',valid.sum()/40,
              'no fitting label',list(z.index[~valid.any(axis=1)]))
    with open(ROOT/'screen.csv','w',newline='') as f:
        t=csv.DictWriter(f,fieldnames=out[0])
        t.writeheader()
        t.writerows(out)


if __name__=='__main__':
    main(sys.argv[1])
