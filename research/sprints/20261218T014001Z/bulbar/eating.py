#!/usr/bin/env python3
"""W13e-h | An eating measure and the number of swallows, n=111.
Python 3.10+, stdlib. All histograms are aggregate stress tests only.
Inputs from Banno et al. 2017, Tables 1-4 (PMC5553229).
"""
from itertools import product
from math import sqrt,ceil,floor

# n=53 with ALSFRS-R swallowing <4, 58 without. Mean and sample SD.
N,M=53,58
DATA={'count':(1.7,.8,1.2,.6),'first':(17.3,19.,11.,17.),
      'oral':(6.7,5.6,3.9,3.3),'PAS':(1.3,.7,1.5,.9),
      'age':(55.8,9.8,50.8,10.4)}

def r(a,s,b,t):
    k=N*M/(N+M)
    return sqrt(k)*(a-b)/sqrt(k*(a-b)**2+(N-1)*s*s+(M-1)*t*t)

def extremes(z):
    u=[r(*(v+w for v,w in zip(z,e))) for e in product([-.05,.05],repeat=4)]
    return min(u),max(u)

def simple():
    c=extremes(DATA['count'])[0]
    for name,z in DATA.items():
        a,b=extremes(z)
        print(name,'point biserial from centers and range',*(round(v,6) for v in (r(*z),a,b)))
        if name!='count':
            u=max(abs(a),abs(b))
            gap=max(0,c*c-u*u)
            print('  count incremental R^2 lower, partial lower',
                  round(gap,6),round(sqrt(gap/(1-u*u)),6))
    # Multiple adjustment diagnostic. Continuous age and first F.
    # At fixed r(F,age), maximize explained variance over rounding.
    endpoints=list(product(extremes(DATA['first']),extremes(DATA['age'])))
    for t in [-.2,0,.1,.25,.4,.5,.6]:
        R=max((a*a+b*b-2*t*a*b)/(1-t*t) for a,b in endpoints)
        print(' F-age corr',t,'age and F R^2 upper',round(R,6),
              'count incremental R^2 lower',round(max(0,c*c-R),6))
    # Direct inference with variable ranks is separate from this calculation.

def histograms(n,mean,sd,maximum,k):
    # z=k*(C-1), nonnegative integer. Return only aggregate ranges,
    # no histogram itself. Require both stated extrema.
    upper=k*(maximum-1)
    ans={}
    def finish(u,b,t,q,p):
        if b<0 or t<0 or q<0 or t>b*u or q>t*u or b*q<t*t:
            return
        if u==0:
            if b>=1 and t==q==0:
                yield (b,)+p
            return
        for w in range(int(u==upper),min(b,t//u,q//(u*u))+1):
            yield from finish(u-1,b-w,t-w*u,q-w*u*u,(w,)+p)
    for t in range(ceil((mean-.05-1)*n*k-1e-8),floor((mean+.05-1)*n*k+1e-8)+1):
        for q in range(ceil((sd-.05)**2*(n-1)*k*k+t*t/n-1e-8),
                       floor((sd+.05)**2*(n-1)*k*k+t*t/n+1e-8)+1):
            if (q-t)%2:
                continue
            lo,hi=n,0
            min_after=[n*4]*(21 if k==1 else 0)
            max_after=[0]*len(min_after)
            for h in finish(upper,n,t,q,()):
                lo=min(lo,n-h[0])
                hi=max(hi,n-h[0])
                for d in range(len(min_after)):
                    min_after[d]=min(min_after[d],trim(h,d,True))
                    max_after[d]=max(max_after[d],trim(h,d,False))
            if hi:
                ans[t,q]=(lo,hi,min_after,max_after)
    return ans

def trim(h,d,top):
    # Sum of integer excess counts after removing d largest or smallest.
    z=0
    for j in (range(len(h)-1,-1,-1) if top else range(len(h))):
        taken=min(d,h[j])
        z+=j*(h[j]-taken)
        d-=taken
    return z

def summary(n,z,k):
    t,q=z
    return 1+t/n/k,sqrt((q-t*t/n)/(n-1))/k

def span(seq):
    return (round(min(seq),6),round(max(seq),6))

def hist_check(k):
    A=histograms(N,1.7,.8,4,k)
    B=histograms(M,1.2,.6,4,k)
    H=histograms(53,1.2,.4,2,k)
    hmin=min(v[0] for v in H.values())/53
    hmax=max(v[1] for v in H.values())/53
    rows=[]
    losses=[]
    for i,j in product(A,B):
        mean,sd=summary(N+M,(i[0]+j[0],i[1]+j[1]),k)
        if not (1.45-1e-8<=mean<=1.55+1e-8 and .75-1e-8<=sd<=.85+1e-8):
            continue
        a0,a1,alow,_=A[i]
        b0,b1,_,bhigh=B[j]
        rho=r(*summary(N,i,k),*summary(M,j,k))
        rows.append((rho,a0/N,a1/N,b0/M,b1/M,a0/N-b1/M,a1/N-b0/M))
        if k==1:
            for d in range(21):
                v=[(alow[l]/(N-l)-bhigh[d-l]/(M-d+l),
                    max(0,a0-l)/(N-l)-min(1,b1/(M-d+l)))
                   for l in range(d+1)]
                losses.append((d,*map(min,zip(*v))))
    vals=list(zip(*rows))
    print('grid',1/k,'valid aggregate moment combinations',len(rows),'corr',span(vals[0]))
    for name,lo,hi in [('lower item',1,2),('full item',3,4),('rate gap',5,6)]:
        print(' ',name,span(vals[lo]+vals[hi]))
    print('  controls',round(hmin,6),round(hmax,6))
    print('  lower item minus controls, full item minus controls',
          *((round(min(vals[a])-hmax,6),round(max(vals[b])-hmin,6))
            for a,b in [(1,2),(3,4)]))
    if k==1:
        for d in range(21):
            u,v=map(min,zip(*(row[1:] for row in losses if row[0]==d)))
            if d in [0,5,10,15,20]:
                print('  deleting up to',d,'mean and proportion gaps lower',round(u,6),round(v,6))

def penetration():
    # Banno Table 4, 19 of 58 with item=4 had a penetration label.
    # Number of C>=2 among these 58 from full-group total moments.
    k=19
    upper=M*.25
    upper2=(M*(4*.25-.25**2)-(M-1)*.55**2)/3
    print('C>=2 caps by mean and by quadratic majorant',
          round(upper,6),round(upper2,6))
    print('required penetration labels among C<2',
          k-floor(upper),k-floor(upper2))
    # In the same group F mean 11.0, SD 17.0, maximum 75 percent.
    # Suppose 8 or more F>=50. At least one value >=74.5.
    # A convex bound minimizes sum of squares with one at 74.5,
    # seven at 50 and the rest equal, using the smallest allowed sum.
    cap=(M-1)*17.05**2+M*11.05**2
    target=M*10.95
    claim=8
    rest=(target-74.5-(claim-1)*50)/(M-claim)
    assert 0<rest<50
    need=74.5**2+(claim-1)*50**2+(M-claim)*rest**2
    print('F square sum upper, required for at least eight F>=50',
          round(cap,6),round(need,6))
    assert need>cap
    print('integer C if at most ten >1, minimum K at C=1, also F<50',
          k-10,k-10-(claim-1))
    print('Figure 1, at least n K without qualitative Q',k-17)

if __name__=='__main__':
    simple()
    hist_check(1)
    hist_check(2)
    penetration()
