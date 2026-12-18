"""P55b. Distribution-free finite ordering bound using binary isotonic blocks.
Dynamic program uses integers only for the frontier. Small cases are checked
against every ordering and a separate isotonic implementation.
"""
from itertools import combinations
from math import lcm,gcd
from fractions import Fraction
import numpy as np
from pathlib import Path
import sys,csv


def frontier(n):
    # Balanced n vs n. cost is total squared error of fitted class labels
    # (-1/+1), scaled by L for exact arithmetic. For a block with a +1 and
    # b -1 labels the cost is 4ab/(a+b).
    L=lcm(*range(1,2*n+1))
    bad=(2*n+2)*L
    assert bad*2<2**63-1
    best=np.full((n+1,n+1,n*n+1),bad,dtype=np.int64)
    best[0,0,0]=0
    dirs=sorted([(p,q)for p in range(n+1)for q in range(n+1)if gcd(p,q)==1],
                key=lambda t:Fraction(t[0],sum(t)))
    for p,q in dirs:
        # Add a block of this composition, any multiplicity, at most once.
        # The increasing class fractions impose the sorted isotonic order.
        prior=best.copy()
        for k in range(1,n//max(p,q)+1):
            a,b=k*p,k*q
            fee=(4*a*b*L)//(a+b)
            for i in range(n+1-a):
                # Put all cases first within a tied block to bound discordances.
                inc=(i+a)*b
                dest=best[i+a,b:,inc:]
                v=prior[i,:n+1-b,:n*n+1-inc]
                np.minimum(dest,v+fee,out=dest)
    m=np.minimum.accumulate(best[n,n,::-1])[::-1]
    assert m[0]==0 and m[-1]==2*n*L and np.all(np.diff(m)>=0)
    return [Fraction(int(z),L)for z in m]


def verify(n,d):
    from scipy.optimize import isotonic_regression
    err=np.full(n*n+1,np.inf)
    for p in combinations(range(2*n),n):
        labels=-np.ones(2*n)
        labels[list(p)]=1
        inversion=sum(n-j+i for i,j in enumerate(p))
        y=isotonic_regression(labels).x
        loss=((labels-y)**2).sum()
        err[inversion]=min(err[inversion],loss)
    e=np.minimum.accumulate(err[::-1])[::-1]
    assert np.allclose(e,list(map(float,d)),atol=1.e-10,rtol=0)
    return len(e)


def limit(d,n,t):
    # Worst possible pooled t under common rows and ordinary unpaired variance.
    r2=t**2/(t**2+2*n-2)
    # Numerical tolerance favors extra inversions. Conditional on supplied moments.
    i=max(k for k,x in enumerate(d)if float(x)<=2*n*(1-r2)+1.e-8)
    # Cantelli on the empirical distribution of independent with-replacement pairs.
    loose=t*t/(t*t+n-1)
    return i,1-i/(n*n),loose


if __name__=='__main__':
    for n in range(1,10):
        print('verified balanced size',n,verify(n,frontier(n)))
    n=15
    d=frontier(n)
    with (Path(sys.argv[1])/'frontier.csv').open('w')as f:
        w=csv.writer(f)
        w.writerow(['at_least_inversions','error_numerator','error_denominator','max_corr_sq'])
        for j,v in enumerate(d):w.writerow([j,v.numerator,v.denominator,float(1-v/(2*n))])
    print([(t,limit(d,n,t))for t in (1,2,3,4,5,6,8,10)])
