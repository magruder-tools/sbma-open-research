"""H07. Distribution-free bounds from rounded aggregate moments.
Standard library only. Fractions throughout every inequality. Do not run with -O.
"""
import csv
from pathlib import Path
from math import comb, floor
from fractions import Fraction as Q
root=Path(__file__).resolve().parent
N=60
actual=list(map(Q,['16.2','4.8','82.7']))
spread=list(map(Q,['4.4','3.6','43.8']))
def evaluate_upper(c,a,b,m0,s0,r,denom):
    """Independent rounding intervals. Maximize each standardized quadratic in its mean."""
    out=c
    for i in range(3):
        low=(actual[i]-r-m0[i])/s0[i]
        high=(actual[i]+r-m0[i])/s0[i]
        values=[low,high]
        if b[i]<0:values.append(max(low,min(high,-a[i]/(2*b[i]))))
        out+=max(a[i]*x+b[i]*x*x for x in values)
        s=spread[i]+(r if b[i]>=0 else -r)
        out+=b[i]*Q(denom,N)*(s/s0[i])**2
    return out*N

# Coefficients ordered constant first.
def plus(*terms):
    return [sum(u[i] for u in terms if i<len(u)) for i in range(max(map(len,terms)))]
def times(a,b):
    z=[Q(0)]*(len(a)+len(b)-1)
    for i,t in enumerate(a):
        for j,v in enumerate(b):z[i+j]+=t*v
    return z
def scale(a,k):return [t*k for t in a]
def bernstein(a,lo,hi):
    """Change variable to lo+(hi-lo)t, then convert to Bernstein form."""
    n=len(a)-1
    q=[sum(a[j]*comb(j,i)*lo**(j-i)*(hi-lo)**i for j in range(i,n+1)) for i in range(n+1)]
    return [sum(q[i]*Q(comb(k,i),comb(n,i)) for i in range(k+1)) for k in range(n+1)]
def check(lo,hi,A,B,C,k,depth=0):
    """Prove A(y)x² + B(y)x + C(y) >= 0 on x,y>=0, xy>=k."""
    assert A[0]>0 and all(t>=0 for t in A) and hi>lo>=0
    def good(q):return min(bernstein(q,lo,hi))>=0
    # Vertex bound valid on the whole real line.
    if good(plus(scale(times(A,C),4),scale(times(B,B),-1))):return 1
    # Otherwise prove non-decrease and non-negativity from the left endpoint.
    if k:
        deriv=plus(scale(A,2*k),[0]+B)
        value=plus(scale(A,k*k),[0]+scale(B,k),[0,0]+C)
    else:
        deriv=B;value=C
    if good(deriv) and good(value):return 1
    if depth>40:raise ValueError((float(lo),float(hi),k))
    m=(lo+hi)/2
    return check(lo,m,A,B,C,k,depth+1)+check(m,hi,A,B,C,k,depth+1)

def region(lo,hi,A,B,C,k,xmin):
    # x >= max(xmin,k/y). When xmin binds, translate x by xmin.
    if xmin==0:return check(lo,hi,A,B,C,k)
    cut=k/xmin
    left=check(lo,min(cut,hi),A,B,C,k) if cut>lo and k>0 else 0
    if cut>=hi:return left
    p=plus(scale(A,2*xmin),B)
    q=plus(scale(A,xmin*xmin),scale(B,xmin),C)
    return left+check(max(lo,cut),hi,A,p,q,0)
def verify(row):
    tag=row[0]
    rounded,k,max_y,sep,c,*rest=map(Q,row[1:])
    a=rest[:3];b=rest[3:6];bonus,tx,ly,denom=rest[6:]
    r=rounded*Q(1,20)
    m0=[t+v*r for t,v in zip(actual,[1,1,-1])]
    s0=[s+v*r for s,v in zip(spread,[1,-1,1])]
    # Add a positive cushion to the intercept of every rounded numerical certificate.
    c+=Q(1,1000)
    # Expand the standardized expression as A(y)x²+B(y)x+C(y), x=T, y=LH.
    sq=[v/s**2 for v,s in zip(b,s0)]
    lin=[v/s-2*w*t for v,s,t,w in zip(a,s0,m0,sq)]
    const=c-sum(t*(l+t*w) for t,l,w in zip(m0,lin,sq))
    A=[sq[0],0,sq[2]];B=[lin[0],lin[2]];C=[const,lin[1],sq[1]]
    num=0
    assert bonus>=0 and bool(bonus)==bool(sep)
    for lo,hi,extra in ([(ly,sep,0),(sep,max_y,bonus)] if sep else [(ly,max_y,0)]):
        num+=region(Q(lo),hi,A,B,plus(C,[-extra]),0,tx)
        if k:num+=region(Q(lo),hi,A,B,plus(C,[-1-extra]),k,tx)
    if tag.startswith(('center','rounded','longer','lower_cut','floor','divisor')):
        assert max_y>actual[1]+r and N*(max_y-actual[1]-r)**2>=(N-1)*denom*(spread[1]+r)**2
    upper=evaluate_upper(c,a,b,m0,s0,r,int(denom))-bonus
    if k==0:assert upper<0
    return dict(certificate=tag,threshold=int(k),cap=float(max_y),split=float(sep),
        min_T=float(tx),min_LH=float(ly),divisor=int(denom),parts=num,numerator=upper.numerator,denominator=upper.denominator,
        upper=float(upper),count_at_most=floor(upper) if k else 'infeasible')
def cantelli(mu,s,k,r):
    u=(s+r)**2*Q(N-1,N)
    return N*u/(u+(k-mu-r)**2)
def main():
    with open(root/'certificates.csv') as f:rows=list(csv.reader(f))[1:]
    proof=[verify(row) for row in rows]
    assert [p['count_at_most'] for p in proof[:6]]==[18,21,14,14,19,19]
    with open(root/'checked.csv','w') as f:
        w=csv.DictWriter(f,proof[0].keys(),lineterminator='\n');w.writeheader();w.writerows(proof)
    for k in (138,120):
        for r in (Q(0),Q(1,20)):
            b=cantelli(actual[2],spread[2],k,r)
            print('Product only',k,float(r),float(b),floor(b))
if __name__=='__main__':main()
