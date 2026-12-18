"""H03d. Rigorous outer intervals using only published summary statistics.
Exact polynomial comparisons throughout, with no subject-level model or random sample.
"""
from pathlib import Path
import csv
from math import comb,lcm
import sympy as sp
Q=sp.Rational
root=Path(__file__).resolve().parent
X,Y=sp.symbols('X Y')
# Larger outward ranges than published, to handle rounding and conversion 3.467 to 3.470.
tbounds=(Q('8.30'),Q('36.70'))
sbounds=(Q('23.25'),Q('97.50'))
mt=(Q('5.585')*Q('3.467'),Q('5.595')*Q('3.470'))
st=(Q('2.065')*Q('3.467'),Q('2.075')*Q('3.470'))
ms=(Q('60.25'),Q('60.35'))
ss=(Q('21.05'),Q('21.15'))
def bernstein(expr):
    # Polynomial is already in normalized coordinates 0 <= X,Y <= 1.
    p=sp.Poly(expr,X,Y)
    n=4
    assert max(p.degree_list())<=n
    values=[[sum(coef*Q(comb(i,a),comb(n,a))*Q(comb(j,b),comb(n,b))
                 for (a,b),coef in p.terms() if a<=i and b<=j)
             for i in range(n+1)] for j in range(n+1)]
    den=lcm(*(int(x.q) for row in values for x in row))
    return [[int(x*den) for x in row]for row in values]
def bisect(m):
    # de Casteljau at 1/2 with common positive multiplier 2^4.
    low=[];high=[]
    for row in zip(*m):
        u=[];v=[]
        while row:
            u.append(row[0]<<(len(row)-1));v.append(row[-1]<<(len(row)-1))
            row=[x+y for x,y in zip(row[:-1],row[1:])]
        low.append(u);high.append(v[::-1])
    return low,high # Axes swap with each call.
def positive(m,depth=0):
    if all(min(q)>=0 for q in m):return 1
    if depth>44:raise ValueError('certificate failed')
    return sum(positive(q,depth+1) for q in bisect(m))
def optimum(domain,center,scale,linear,quad,direction):
    l,h=[(x-center)/scale for x in domain]
    pts=[l,h]
    if quad:pts.append(max(l,min(h,-linear/(2*quad))))
    return direction*max(direction*(linear*z+quad*z*z) for z in pts)
def bound(m,s,domain,center,scale,linear,quad,direction,missing):
    e=optimum(m,center,scale,linear,quad,direction)
    v=direction*max(direction*quad*divisor*(sigma/scale)**2 for divisor in [28,29] for sigma in s)
    b=29*e+v
    if missing:b-=optimum(domain,center,scale,linear,quad,-direction)
    return b/(29-missing)
def verify(row):
    alb,mass,affinity,side,*co=row
    c,u,v,b,d=map(Q,co)
    N=1+36000*Q(alb)/Q(mass);k=Q(affinity)
    x=tbounds[0]+X*(tbounds[1]-tbounds[0])
    y=sbounds[0]+Y*(sbounds[1]-sbounds[0])
    t0,t1=Q('19.4'),Q('7.2');s0,s1=Q('60.3'),Q('21.1')
    t=(x-t0)/t1;s=(y-s0)/s1
    q=c+u*t+v*s+b*t*t+d*s*s
    p=N*k*q*q+(N+k*(y-x))*q-x
    sign=1 if side=='high' else -1
    # The quadratic has one negative and one positive root. At an upper
    # bound, q must be nonnegative with p>=0. At a lower bound p<=0 suffices.
    checks=positive(bernstein(sign*p))
    if sign>0:checks+=positive(bernstein(q))
    for missing in (0,1):
        limit=c+bound(mt,st,tbounds,t0,t1,u,b,sign,missing)+bound(ms,ss,sbounds,s0,s1,v,d,sign,missing)
        yield dict(alb_gL=alb,alb_mass=mass,affinity=float(k),paired=29-missing,side=side,
                   checked_parts=checks,exact=str(limit),nmolL=float(limit),
                   ngdL=float(limit*Q('28.84244')))
if __name__=='__main__':
    with open(root/'numbers.csv') as f:params=list(csv.reader(f))[1:]
    ans=[]
    for row in params:ans+=list(verify(row))
    with open(root/'bounds.csv','w')as f:
        w=csv.DictWriter(f,ans[0].keys(),lineterminator='\n');w.writeheader();w.writerows(ans)
