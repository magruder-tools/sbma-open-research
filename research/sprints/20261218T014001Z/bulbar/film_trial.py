#!/usr/bin/env python3
"""W15 | A secondary swallowing contrast in the NIH trial.
Python 3.10+ and SciPy. No response vectors or individual data.
"""
from math import sqrt,ceil,floor
from scipy.stats import t

def compare(n,m,p,a,s,h):
    # Independent groups: n placebo, m active. Change scores p, a.
    x,y=s*s/n,h*h/m
    w=(x+y)**2/(x*x/(n-1)+y*y/(m-1))
    df=n+m-2
    pooled=((n-1)*s*s+(m-1)*h*h)/df
    for name,v,dof in [('Welch',x+y,w),('pooled',pooled*(1/n+1/m),df)]:
        d=a-p
        b=t.ppf(.975,dof)*sqrt(v)
        prob=2*t.sf(abs(d)/sqrt(v),dof)
        print(n,m,name,'difference, SE, 95% interval, P',
              *(round(float(z),6) for z in (d,sqrt(v),d-b,d+b,prob)))

def possible(n,mean,sd,ds=.005,k=6):
    # Necessary aggregate moment compatibility on score grid 1/k.
    # Sum of squares and sum must have the same parity.
    for total in range(ceil((mean-.005)*n*k-1e-8),floor((mean+.005)*n*k+1e-8)+1):
        lo=ceil((sd-ds)**2*(n-1)*k*k+total*total/n-1e-8)
        hi=floor((sd+ds)**2*(n-1)*k*k+total*total/n+1e-8)
        if lo+(lo-total)%2<=hi:
            return True
    return False

def check():
    print('24 months. Published paper counts and SDs')
    compare(5,7,-.53,-.14,.46,.54)
    print('Registry rounded SDs with either published or displayed registry counts')
    for n,m in [(5,7),(23,21)]:
        compare(n,m,-.53,-.14,.5,.5)
    print('For each denominator pair, range stress across rounded input extremes')
    for n,m in [(5,7),(23,21)]:
        # In both cases the two SDs are printed as 0.5.
        # SE is increasing in each variance. Degrees of freedom
        # lie between min(n,m)-1 and n+m-2.
        pmax=2*t.sf(.38/(.55*sqrt(1/n+1/m)),min(n,m)-1)
        pmin=2*t.sf(.40/(.45*sqrt(1/n+1/m)),n+m-2)
        print(n,m,'conservative Welch P interval',round(pmin,6),round(pmax,6))
    for label,mu,delta in [('placebo',3.67,-.53),('active',3.69,-.14)]:
        print(label,'half of relative change, original, minus one, reversed score',
              round(50*delta/mu,4),round(50*delta/(mu-1),4),round(-50*delta/(5-mu),4))
    for mult in (6,12):
        print('grid 1/',mult)
        for n,x,s in [(6,3.67,.35),(9,3.69,.37),(5,-.53,.46),(7,-.14,.54)]:
            print('paper mean and SD compatible in necessary test',
                  n,x,possible(n,x,s,.005,mult))
        for x,s,n,r in [(-.25,.4,6,23),(.06,.6,9,21),(-.53,.5,6,23),(-.14,.5,9,21)]:
            count=lambda i:possible(i,x,s,.05,mult)
            print('registry mean',x,'baseline subset denominators passing',
                  [i for i in range(2,n+1) if count(i)],'registry n passes',count(r))

if __name__=='__main__':
    check()
