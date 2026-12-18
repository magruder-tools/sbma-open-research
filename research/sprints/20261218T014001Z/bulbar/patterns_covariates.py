#!/usr/bin/env python3
"""W13q | Can one background measure absorb the observed association?
Banno et al. Table 1 and Figure 1. Python 3.10+, standard library.
"""
from itertools import product
from math import sqrt
from patterns import Q,V

n,m=53,58

def corr(balance,a,b):
    # Difference in group means and two sample SDs.
    k=n*m/(n+m)
    return balance*sqrt(k)/sqrt(k*balance**2+(n-1)*a*a+(m-1)*b*b)

def binary(x,y):
    return corr(x/n-y/m,sqrt(x*(n-x)/(n*(n-1))),sqrt(y*(m-y)/(m*(m-1))))

q=binary(Q[2],Q[1])
v=binary(V[2],V[1])

def span(u,a,w,b):
    z=[corr(u+i-w-j,a+k,b+l) for i,j,k,l in product([-.05,.05],repeat=4)]
    return min(z),max(z)

def certificate(r,r2):
    # r=correlation of eating group with repeated swallowing.
    # r2=upper bound on variance fraction of group fitted by covariates.
    gap=max(0,r*r-r2)
    return round(gap,7),round(sqrt(gap/(1-r2)),7)

def ages():
    age=span(55.8,9.8,50.8,10.4)
    duration=span(11.3,8.5,10.7,7.5)
    onset=span(44.5,11,40,12.2)
    print('Q vs item, V vs item',round(q,7),round(v,7))
    print('covariate, marginal correlation, guaranteed Q incremental R^2 and positive partial')
    for label,rg in [('age',age),('duration',duration),('onset',onset),('V',[v])]:
        print(label,[round(r,7) for r in rg],*certificate(q,max(rg)**2))
    # Age=onset+duration would imply the following age-duration correlation.
    # Widths of intervals for total SDs allow rounding in every direction.
    lo=(10.35**2+7.95**2-11.85**2)/(2*10.45*8.05)
    hi=(10.45**2+8.05**2-11.75**2)/(2*10.35*7.95)
    def two(p,t,lower,upper):
        # Upper bound over a box for r1,r2,x. Convex on each axis
        # by positive quadratic forms or the (1+x),(1-x) representation.
        return max((a*a+b*b-2*x*a*b)/(1-x*x)
                   for a,b,x in product(p,t,[lower,upper]))
    r2=two(age,duration,lo,hi)
    print('age + duration if age=duration+onset, correlation bounds, R^2 upper, certificates',
          round(lo,7),round(hi,7),round(r2,7),*certificate(q,r2))
    for low,high in [(-.4,.9),(0,.85),(-.6,.9)]:
        r2=two(age,[v],low,high)
        print('age + V if age-V between',low,high,round(r2,7),*certificate(q,r2))

def severity(step):
    # Total ALSFRS-R X minus its swallowing item U. In the lower
    # group let d=mean(3-U), 0<=d<=3. In the other group U=4.
    # Sup norm interval calculation in d. The optional integer
    # variant also requires integer ALS totals and deficits.
    sx=4.05*sqrt(n-1)
    sy=2.95
    best=0.
    for i in range(step):
        a,b=3*i/step,3*(i+1)/step
        dm=min(max(1.5,a),b)
        sd=sqrt(n*dm*(3-dm))
        # Centered norm lower in the lower-item group after removing U.
        t=sx-min(sd,n*(39.35-29)*b/sx)
        h=max(abs(3-a),abs(2.80-b))
        best=max(best,corr(h,t/sqrt(n-1),sy))
    print('ALS total except swallowing, any d |r| upper, certificates',
          round(best,7),*certificate(q,best**2))
    # Tighter check requiring total sums in all three samples.
    z=0.
    for x,y,d0 in product(range(2081,2086),range(2503,2509),range(3*n+1)):
        if not 41.35*(n+m)<=x+y<=41.45*(n+m):
            continue
        d=d0/n
        t=sx-min(sqrt(n*d*(3-d)),(x-29*n)*d/sx)
        z=max(z,corr(abs(y/m-1-x/n-d),t/sqrt(n-1),sy))
    print('if integer scores',round(z,7),*certificate(q,z**2))
    weak=binary(Q[2]-1,Q[1]+1)
    print('±1 Q count per group toward null',round(weak,7),*certificate(weak,z**2))
    # Other single predictors. Upper bounds above q are inconclusive.
    nonbulbar=corr(43.25-11.45-39.25+9.75,4.05-1.45,2.95-.85)
    print('nonbulbar total alone |r| upper by triangle',round(nonbulbar,7))
    print('unmodified total includes eating item, |r| upper',
          round(abs(span(39.3,4.1,43.2,3.)[0]),7))
    print('bulbar except swallowing |r| upper by mean gap and full group SD',
          round(corr(max(abs(11.55-4-9.65+3),abs(11.45-4-9.75)),0,.75),7))

if __name__=='__main__':
    ages()
    severity(30000)
