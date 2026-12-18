"""R04b. A separate nine-equation enclosure and one test equation."""
import sys,csv
from scipy.stats import t as student
from pathlib import Path
from itertools import product
from math import sqrt,sin,cos,atan2,hypot,acos,pi,asin
from scipy.optimize import brentq
import openpyxl
P=pi/2
PAD=1e-11
ROOT=Path(__file__).resolve().parent


def source(path):
    sheet=openpyxl.load_workbook(path,read_only=True,data_only=True)['Fig4']
    edges={}
    for n,row in enumerate(sheet.iter_rows(values_only=True),1):
        if n not in (42,128,225,345,572,739,1047,1100,1158,1170):
            continue
        a,site,b,r,t,p=row
        assert site=='UCL'
        if b=='Creatine.Kinase':b='CK'
        edge=tuple(sorted((a,b)))
        d=15 if n==1100 else 14
        assert abs(p-student.sf(abs(t),d)*2)<1e-8
        edges[edge]=(r,t/sqrt(t*t+d))
    assert len(edges)==10
    return edges


def around(l,h):
    return (l+h)/2,(h-l)/2


def possibilities(x,d,r,c,eps):
    # Any change in x of size d changes predicted r by at most d.
    a,b=sin(x),c*cos(x)
    radius=hypot(a,b)
    e=d+2*eps+PAD
    if abs(r)>radius+e:return []
    if radius<1e-10:return [(0,P)]
    f=atan2(a,b)
    mx=acos(max(-1.,min(1.,(r-e)/radius)))
    mn=acos(max(-1.,min(1.,(r+e)/radius)))
    out=[]
    for shift in [0.,-2*pi,2*pi]:
        for l,h in [(f+mn,f+mx),(f-mx,f-mn)]:
            low=max(l+shift-PAD,-P)
            high=min(h+shift+PAD,P)
            if low<=high:out.append(around(low,high))
    return out


def test(edges,depth,eps,root='Creatinine'):
    # No single sign is assumed except that the root can be made nonnegative.
    sub={k:val for k,val in edges.items() if set(k)!={'6MWT','TPM3'}}
    stars={next(x for x in pair if x!=root):val for pair,val in sub.items() if root in pair}
    assert len(stars)==4
    checks=[(a,b,r,c) for (a,b),(r,c) in sub.items() if root not in (a,b)]
    stack=[(0.,P,0)]
    out=[]
    while stack:
        l,h,d=stack.pop()
        mid,rad=around(l,h)
        inv=[possibilities(mid,rad,r,c,eps) for r,c in stars.values()]
        for choices in product(*inv):
            z=dict(zip(stars,choices))
            z[root]=(mid,rad)
            for a,b,r,c in checks:
                s,f=z[a]
                t,g=z[b]
                err=abs(sin(s)*sin(t)+c*cos(s)*cos(t)-r)
                if err>2*eps+f+g+PAD:
                    break
            else:
                if d==depth:
                    out.append(z)
                else:
                    stack.extend([(l,mid,d+1),(mid,h,d+1)])
                    break
    assert out
    # Union enclosure of correlations at accepted leaf boxes.
    return {k:(sin(min(z[k][0]-z[k][1] for z in out)),
               sin(max(z[k][0]+z[k][1] for z in out))) for k in out[0]}


def maximum(loss,u,v,c):
    U=sqrt(loss+(1-loss)*u*u)
    V=sqrt(loss+(1-loss)*v*v)
    assert c<0
    return U*V+c*sqrt((1-U*U)*(1-V*V))


def main(path):
    edges=source(path)
    r,c=edges[('6MWT','TPM3')]
    print('test cell',r,c)
    out=[]
    for eps,depth in [(3e-9,27),(1e-7,23),(1e-6,20),(1e-5,17),(1e-4,14)]:
        for root in ['CK','Creatinine','ALT']:
            z=test(edges,depth,eps,root)
            u,v=[max(map(abs,z[k]))+PAD for k in ['TPM3','6MWT']]
            loss=1-.989324*(1-1/17**2)
            m=maximum(loss,u,v,c+eps)
            need=0 if maximum(0,u,v,c+eps)>=r-eps else brentq(
                lambda d: maximum(d,u,v,c+eps)-r+eps,0,1)
            record=dict(entry_error=eps,root=root,depth=depth,TPM3_bound=u,walk_bound=v,
                   lab_loss_ceiling=loss,max_r=m,observed_min=r-eps,loss_needed=need,
                   contradicted=m<r-eps)
            out.append(record)
            print(*record.values(),flush=True)
    with open(ROOT/'local.csv','w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=out[0])
        w.writeheader()
        w.writerows(out)


if __name__=='__main__':

    main(sys.argv[1])
