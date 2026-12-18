#!/usr/bin/env python3
"""W13r | Compatibility of Table 2 and 3 t test labels.
Python 3.10+ and SciPy. Exact score grids and conventional t tests
only, two-sided and unadjusted. Print aggregate ranges only.
"""
from functools import lru_cache
from itertools import product
from math import sqrt
from scipy.special import stdtr
from eating import N,M,histograms,summary

@lru_cache(None)
def pvalue(u,n,v,m,k,pooled):
    a,s=summary(n,u,k)
    b,t=summary(m,v,k)
    if pooled:
        df=n+m-2
        var=((n-1)*s*s+(m-1)*t*t)/df*(1/n+1/m)
    else:
        x,y=s*s/n,t*t/m
        var=x+y
        df=var**2/(x*x/(n-1)+y*y/(m-1))
    return 2*stdtr(df,-abs(a-b)/sqrt(var))

def test(k):
    a=histograms(N,1.7,.8,4,k)
    b=histograms(M,1.2,.6,4,k)
    h=histograms(53,1.2,.4,2,k)
    eligible=[]
    for i,j in product(a,b):
        t=tuple(x+y for x,y in zip(i,j))
        u,s=summary(N+M,t,k)
        if 1.45-1e-8<=u<=1.55+1e-8 and .75-1e-8<=s<=.85+1e-8:
            eligible.append((i,j,t))
    for pooled in [True,False]:
        hits=both=0
        lows=[]
        gaps=[]
        for i,j,t in eligible:
            p3=pvalue(i,N,j,M,k,pooled)
            if .0005<=p3<=.0015:
                hits+=1
                p2=min(pvalue(t,N+M,c,53,k,pooled) for c in h)
                lows.append(p2)
                if p2<.001:
                    both+=1
                    gaps.append(a[i][0]/N-b[j][1]/M)
        print('step',1/k,'pooled',pooled,'total moment pairs, Table 3 P, both',
              len(eligible),hits,both,'lowest Table 2 P given Table 3',
              round(float(min(lows)),8) if lows else '-',
              'minimum group rate gap given both',
              round(min(gaps),6) if gaps else '-')

if __name__=='__main__':
    test(1)
    test(2)
