#!/usr/bin/env python3
"""W13i-p | Compare the groups in Banno 2017 Fig 1. Python 3.10+.
Source numeric calibration and independent checks in patterns_scan.py.
No original figures or individual records.
"""
from math import comb,erfc,exp,log,sqrt
from itertools import product

# Order: healthy controls, SBMA swallowing item =4, item <4.
N=[53,58,53]
V=[23,45,48]
Q=[16,17,37]
PAIR=['healthy','full','lower']

def fisher(n,x,m,y):
    # Two-sided, probability ordering. All comparisons here are descriptive.
    k=x+y
    def mass(t):
        return comb(n,t)*comb(m,k-t)
    obs=mass(x)
    return sum(mass(z) for z in range(max(0,k-m),min(n,k)+1) if mass(z)<=obs)/comb(n+m,k)

def chi(n,x,m,y):
    z=(x/n-y/m)/sqrt((x+y)*(n+m-x-y)/(n+m)**2*(1/n+1/m))
    return erfc(abs(z)/sqrt(2))

def wilson(n,x,z=1.95996398454):
    p=x/n
    m=(p+z*z/(2*n))/(1+z*z/n)
    d=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return m-d,m+d

def rd(n,x,m,y):
    a,b=wilson(n,x)
    c,d=wilson(m,y)
    u,v=x/n,y/m
    return u-v,u-v-sqrt((u-a)**2+(d-v)**2),u-v+sqrt((b-u)**2+(v-c)**2)

def paired(n,x,y):
    # Largest possible exact two-sided conditional McNemar p over all tables.
    r=0.
    for both in range(max(0,x+y-n),min(x,y)+1):
        t=x+y-2*both
        p=2*sum(comb(t,j) for j in range(min(x,y)-both+1))/2**t
        r=max(r,min(1,p))
    return r

def links():
    for name,row in [('vallecular',V),('piecemeal',Q)]:
        print(name,'original Pearson chi-square p A, B',
              chi(111,sum(row[1:]),53,row[0]),chi(53,row[2],58,row[1]))
        for a,b in [(1,0),(2,0),(2,1)]:
            n,x,m,y=N[a],row[a],N[b],row[b]
            print(PAIR[a],'-',PAIR[b],'RD, Newcombe 95%, two-sided Fisher p',
                  *(round(z,7) for z in (*rd(n,x,m,y),fisher(n,x,m,y))))
    z=fisher(58,45,53,23)
    print('V full vs healthy, arbitrary 42/120 comparisons',
          round(42*z,6),round(120*z,6))
    print('V, full vs healthy ±1 in each toward null, Fisher p',round(fisher(58,44,53,24),7))
    print('V, hypothetical 53 matched pairs, largest p',
          round(max(paired(53,u,23) for u in range(40,46)),7))
    # Split the excess of the two findings above the observed control rate.
    # The smaller full group mean difference for Q may be negative.
    for name,row in [('V',V),('Q',Q)]:
        print(name,'excess expected counts using observed control rate (full, lower)',
              *(round(row[i]-N[i]*row[0]/N[0],5) for i in (1,2)))

def split():
    for j,(n,v,q) in enumerate(zip(N,V,Q)):
        lo,hi=max(0,v-q),min(v,n-q)
        print(PAIR[j],'V without Q possible n and proportion',lo,hi,
              *(round(z/n,5) for z in (lo,hi)),
              'V vs Q max exact paired p',round(paired(n,v,q),8))
    # Unknown same-participant covariance of V and Q.
    # For D=V-Q, E[D^2] is maximized by minimizing overlap.
    def var(n,v,q):
        discord=min(v+q,2*n-v-q)
        return (discord/n-((v-q)/n)**2)/(n-1)
    delta=(V[1]-Q[1])/N[1]-(V[0]-Q[0])/N[0]
    upper=sqrt(sum(var(N[i],V[i],Q[i]) for i in [0,1]))
    print('Difference of paired V-Q margins full minus healthy, SE upper',
          round(delta,6),round(upper,6))
    # Avoid interpreting the bound separation as significant.
    for label,other in [('lower',16),('healthy',23)]:
        print('smallest RD V without Q vs',label,'and Fisher p at this RD',
              round(28/58-other/53,6),round(fisher(58,28,53,other),6))
    print('±1 per bar, full lower vs healthy/lower upper',
          round(26/58,6),round(24/53,6),round(17/53,6))

def ceiling():
    # Integer bulbar total among full swallowing item participants.
    # d is deficit from 12. The minimum total was 9, maximum 12.
    sizes=[]
    for d1,d2,d3 in product(range(59),range(59),range(1,59)):
        d0=58-d1-d2-d3
        if d0<1:
            continue
        mu=(d1+2*d2+3*d3)/58
        s=sqrt((d1+4*d2+9*d3-58*mu**2)/57)
        if .45-1e-8<=mu<=.55+1e-8 and .75-1e-8<=s<=.85+1e-8:
            sizes.append(d0)
    print('bulbar ceiling range',min(sizes),max(sizes))
    print('max non-ceiling by sum of d(4-d)/3',
          round((58*(4*.55-.55**2)-57*.75**2)/3,6))
    for k in [min(sizes),41]:
        print('bulbar ceiling size, minimum V count, minimum share',
              k,k-(58-45),round(1-(58-45)/k,6))

def age():
    # Taylor bound for a common age-only logistic probability.
    # If p(age)=logistic(a+b age), |p'|<=|b|/4 and |p''|<=b²/(6 sqrt(3)).
    # Expand about 50.8. Each age mean is within .05 of this and SDs
    # round to 10.4 (full) and 9.0 (controls). Sample SD convention.
    variance=10.45**2*57/58+9.05**2*52/53+2*.05**2
    u=variance/(12*sqrt(3))
    v=.1/4
    for delta in [45/58-23/53,44/58-24/53]:
        b=(sqrt(v*v+4*u*delta)-v)/(2*u)
        print('gap',round(delta,6),'necessary odds ratio per decade',round(exp(10*b),5))
    for ratio in [2,3,5]:
        b=log(ratio)/10
        print('decade OR',ratio,'absolute expected difference upper',round(u*b*b+v*b,6))

def subgroup(n,r,q,m,s,t):
    # Compare Q prevalences among R-positive in groups of n vs m.
    # Enumerate all joint overlaps compatible with given margins.
    first=range(max(0,r+q-n),min(r,q)+1)
    second=range(max(0,s+t-m),min(s,t)+1)
    tests=[(*rd(r,x,s,y),fisher(r,x,s,y)) for x,y in product(first,second)]
    return min(first),max(first),min(second),max(second),min(z[0] for z in tests),max(z[0] for z in tests),min(z[1] for z in tests),max(z[2] for z in tests),max(z[3] for z in tests)

def conditioned():
    # Nagoya Figure 1 and Table 4. Tokyo thesis section 3.
    for label,z in [('V positive',(53,48,37,58,45,17)),
                    ('no Table 4 penetration',(53,43,37,58,39,17)),
                    ('Tokyo broad phases',(27,25,13,11,6,0))]:
        print(label,'overlap range lower item then full (Tokyo symptomatic then other),',
              'RD range, union limits nominal 95%, max Fisher p',
              *(round(v,7) for v in subgroup(*z)))
    # At most one count error in each of four margins.
    bounds=[subgroup(53,48+a,37+b,58,45+c,17+d) for a,b,c,d
            in product((-1,0,1),repeat=4)]
    print('V-positive comparison ±1 per bar, minimum RD, max p',
          round(min(z[4] for z in bounds),6),round(max(z[8] for z in bounds),6))
    # Probability of V in Q-negative from Nagoya.
    z=subgroup(58,41,45,53,37,23)
    print('V among those without Q, full vs healthy min RD max p',round(z[4],6),round(z[8],6))
    # Tokyo broad pharyngeal with no broad oral sign.
    for label,n,v,q in [('without',11,6,0),('with',27,25,13)]:
        print('Tokyo',label,'difficulty, pharyngeal only proportions',
              round(max(0,v-q)/n,6),round(min(v,n-q)/n,6))

if __name__=='__main__':
    links()
    split()
    ceiling()
    age()
    conditioned()
