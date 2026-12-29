"""Bounds for rank correlations from image-coordinate intervals and omitted points."""
import numpy as np
from itertools import permutations
from scipy.stats import rankdata
def length(n):return n*(n*n-1)/12

def band(x,y,xlo,xhi,ylo,yhi):
    """Enclose every Spearman rho under any strict rank choices in both intervals."""
    n=len(x)
    def part(vals,lo,hi):
        assert (lo<=vals).all() and (hi>=vals).all()
        r=rankdata(vals,method='ordinal').astype(int)
        # A rank reversal is possible only where these intervals allow it.
        movable=(r[:,None]>r[None,:])&(lo[:,None]<hi[None,:])
        # Bound magnitude of rank shift in each direction.
        d=np.maximum(movable.sum(0),movable.sum(1))
        return r,movable,d
    r,rx,dx=part(x,xlo,xhi);s,sy,dy=part(y,ylo,yhi)
    center=(r-(n+1)/2)@(s-(n+1)/2)
    # rank product after perturbation = nominal product + each linear effect
    # and the product of shifts. Each pair reversal contributes the difference
    # in nominal ranks of the opposite variable to the respective linear effect.
    ds=(s[None,:]-s[:,None])[rx]
    dr=(r[None,:]-r[:,None])[sy]
    v=np.r_[ds,dr]
    low=center+v[v<0].sum()-dx@dy
    high=center+v[v>0].sum()+dx@dy
    return np.clip(np.array([low,high])/length(n),-1,1)

def augment(interval,n,N):
    """The unscaled sum of weighted inversions cannot decrease on insertion.
    Apply this to both response orders for two-sided bounds. Strict ranks.
    """
    assert 2<=n<=N
    a,b=interval
    q=length(n)/length(N)
    return -1+(1+a)*q,1-(1-b)*q

def verify():
    for n in range(2,6):
        x=np.arange(n)
        for p in permutations(x):
            y=np.asarray(p)
            # Every position of an extra point, on each axis.
            def rho(x,y):
                return 1-((x-y)**2).sum()/(2*length(len(x)))
            z=rho(x,y)
            bounds=augment((z,z),n,n+1)
            def insert(v):
                return [np.r_[v+(v>=j),j] for j in range(n+1)]
            r=[rho(q,w) for q in insert(x) for w in insert(y)]
            assert np.allclose(bounds,[min(r),max(r)])
    rng=np.random.default_rng(20261229)
    for n in range(3,7):
        for _ in range(20):
            x=rng.normal(size=n);y=rng.normal(size=n)
            def allranks(v):
                rr=np.array(list(permutations(range(n))))
                cond=np.argwhere(v[:,None]+.32<=v[None,:]-.32)
                for i,j in cond:rr=rr[rr[:,i]<rr[:,j]]
                return rr-(n-1)/2
            v=allranks(x)@allranks(y).T/length(n)
            a,b=band(x,y,x-.32,x+.32,y-.32,y+.32)
            assert v.min()>=a-1e-13 and v.max()<=b+1e-13
if __name__=='__main__':verify()
