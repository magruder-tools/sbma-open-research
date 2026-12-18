"""R04. Check whether the 18-row walk block is compatible with R03."""
import sys,math
from pathlib import Path
from itertools import combinations
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'age'))
from clinical import parts as p
sys.dont_write_bytecode=True
ROOT=Path(__file__).resolve().parent
# Lower endpoint from R03, rounded down. This is the 2.1e-8 scan.
KEEP=.989329765
S2=1-KEEP*(1-1/17**2)
EPS=3e-9


def load(path):
    data,_=p.read_workbook(path)
    f,b,_,g,walk=p.split_blocks(data)
    z=data[data.Study.eq('UCL')&data['class'].eq('protein')&data.Trait.eq('6MWT')].copy()
    assert len(z)==40 and (z.df==15).all()
    z=z.set_index('Protein').sort_index()
    for block,e,anchor,label in [(b,EPS,'Creatinine','lab'),(f,1e-13,'Walking','item')]:
        st=p.pair_solutions(block,label,e,False)
        direction,error=p.directions(st,anchor)
        vals,unc=p.row_loadings(block,direction,error,e)
        z[label]=vals
        z[label+'_err']=unc
        if label=='lab':
            fits=[p.solve_two(walk.set_index('Protein'),direction,error,list(pair),e)
                  for pair in combinations(p.LAB,2)]
            k=min(fits,key=lambda x:x[-1])
            wh,err=k[0][0],k[-1]
            assert all(abs(q[0][0]-wh)<=q[-1]+err for q in fits)
    return z,wh,err


def bound(x,e,s2=S2):
    return math.sqrt(s2+(1-s2)*min(1,abs(x)+e)**2)


def permitted(r,c,B,tol=2*EPS+1e-11):
    # v=|corr(H,W)|. Solve r = v u + c sqrt(1-u^2) sqrt(1-v^2)
    # over all -B <= u <= B at once. Reflect both r and c as needed.
    if c<0:c=-c;r=-r
    A=c*math.sqrt(1-B*B)
    peak=math.atan2(B,A)
    stop=math.pi/2
    def lower(t):
        return A*math.cos(t)-B*math.sin(t)
    def upper(t):
        a=math.sin(t)
        b=c*math.cos(t)
        radius=math.hypot(a,b)
        return radius if a<=B*radius else a*B+A*math.cos(t)
    if r+tol<lower(stop) or r-tol>upper(peak):
        return (1.,0.)
    a=0. if lower(0)<=r+tol else brentq(lambda t:lower(t)-r-tol,0,stop)
    b=0. if upper(0)>=r-tol else brentq(lambda t:upper(t)-r+tol,0,peak)
    d=stop if upper(stop)>=r-tol else brentq(lambda t:upper(t)-r+tol,peak,stop)
    return max(0,math.sin(max(a,b))-1e-10),min(1,math.sin(d)+1e-10)


def main(path):
    z,w,d=load(path)
    print('lab walk loading abs',abs(w),'err',d,'walk ceiling',bound(w,d),'loss ceiling',S2)
    for label in ['lab','item']:
        u=[bound(x,e) for x,e in zip(z[label],z[label+'_err'])]
        ranges=np.array([permitted(r,c,v) for r,c,v in zip(z.r,z.C,u)])
        l,h=ranges.T
        print(label,'low',l.max(),'high',min(h.min(),bound(w,d)),
              'markers',z.index[l.argmax()],z.index[h.argmin()],
              'failed individual',sum(l>np.minimum(h,bound(w,d))))
        print('loo',[(z.index[i],max(np.delete(l,i)),min(np.delete(h,i))) for i in {l.argmax(),h.argmin()}])
    print('lower bound using no nesting',max(permitted(r,c,1.)[0] for r,c in zip(z.r,z.C)))


if __name__=='__main__':
    main(sys.argv[1])
