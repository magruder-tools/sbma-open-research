"""H07. Alternate exact proof using SymPy polynomial sign charts, no prove.py imports."""
from pathlib import Path
import csv
import sympy as sp
R=sp.Rational
root=Path(__file__).resolve().parent
x,y,z=sp.symbols('x y z')
def line_signs(g,k,lo,hi,x0):
    if hi<=lo:return 0
    # On this whole interval a single formula describes the allowable left endpoint.
    d=sp.Symbol('d')
    edge=k/y if k>0 and (hi+lo)*x0<2*k else x0
    # Clearing y² on y>0 preserves the sign on every open subinterval.
    shifted=sp.Poly(sp.expand(y**2*g.subs(x,d+edge)),d)
    a,b,c=shifted.all_coeffs()
    disc=4*a*c-b*b
    p=sp.Poly(a*b*c*disc,y)
    assert not p.is_zero
    # The minimum for d>=0 varies continuously for y>0, so test every
    # open cell split by all polynomial roots. Handle y=0 by continuity
    # for k=0. If k>0, no finite x is allowed there.
    assert sp.Poly(g,x).LC().subs(y,lo)>0
    assert all(v>=0 for v in sp.Poly(sp.Poly(g,x).LC(),y).all_coeffs())
    cuts=sp.intervals(p,eps=R(1,10**16),inf=lo,sup=hi)
    pts=[]
    left=lo
    for (l,r),mult in cuts:
        if l==lo==r:continue
        assert l>left and r<=hi
        pts.append((l+left)/2)
        left=r
    if left<hi:pts.append((left+hi)/2)
    else:assert cuts[-1][0][0]==hi
    for t in pts:
        A,B,C=[v.subs(y,t) for v in (a,b,c)]
        assert A>0 and C>=0 and (B>=0 or 4*A*C>=B*B)
    return len(pts)
def check(g,k,lo,hi,x0):
    if x0 and lo<k/x0<hi:
        return line_signs(g,k,lo,k/x0,x0)+line_signs(g,k,k/x0,hi,x0)
    return line_signs(g,k,lo,hi,x0)
def verify(row,answer):
    name=row[0]
    rounded,t,Y,H,c,*u=map(R,row[1:])
    l,m,j,o,f,p,d,tx,ly,div=u
    r=rounded/20
    g=c+R(1,1000)
    total=g*60
    for v,mean,sd,a,b,d1,d2 in [(x,162,44,l,o,1,1),(y,48,36,m,f,1,-1),(z,827,438,j,p,-1,1)]:
        mean=R(mean,10);sd=R(sd,10)
        t1=(v-mean-r*d1)/(sd+r*d2)
        part=a*t1+b*t1**2
        g+=part
        # Evaluate both ends of each mean and standard-deviation interval.
        # Include any stationary point inside the allowed means.
        A,B,C=sp.Poly(part,v).all_coeffs()
        means=[mean-r,mean+r]
        if A and mean-r<=-B/(2*A)<=mean+r:means.append(-B/(2*A))
        total+=max(60*(A*h*h+B*h+C)+A*div*w*w for h in means for w in (sd-r,sd+r))
    assert answer['certificate']==name
    assert total-d==R(answer['numerator']+'/'+answer['denominator'])
    if answer['count_at_most']=='infeasible':assert total<0
    else:assert sp.floor(total-d)==int(answer['count_at_most'])
    g=sp.expand(g.subs(z,x*y))
    n=0
    for lo,hi,offset in ([(ly,H,0),(H,Y,d)] if H else [(ly,Y,0)]):
        n+=check(g-offset,0,lo,hi,tx)
        if t:n+=check(g-offset-1,t,lo,hi,tx)
    return n
if __name__=='__main__':
    with open(root/'certificates.csv') as f:raw=list(csv.reader(f))[1:]
    with open(root/'checked.csv') as f:rows=list(csv.DictReader(f))
    assert len(raw)==len(rows)==18
    print(len(rows),'proofs,',sum(verify(a,b) for a,b in zip(raw,rows)),'sign regions')
