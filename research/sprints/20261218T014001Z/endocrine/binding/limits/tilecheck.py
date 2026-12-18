"""Independent adaptive rectangle check for H03d. Double precision, no polynomial library."""
import numpy as np
import csv
from pathlib import Path
root=Path(__file__).resolve().parent
def rangeq(low,high,u,v):
    a=u*low+v*low**2
    b=u*high+v*high**2
    z=np.clip(-u/(2*v),low,high)
    g=u*z+v*z*z
    return np.minimum(np.minimum(a,b),g),np.maximum(np.maximum(a,b),g)
def validate(params):
    alb,mass,k,side,*q=params
    a,b,s,t,r=map(float,q)
    K=float(k);H=1+36000*float(alb)/float(mass)
    def F(x,y):
        B=H+K*(y-x)
        return (-B+np.sqrt(B**2+4*H*K*x))/(2*H*K)
    limits=np.array([[8.30,36.70,23.25,97.50]])
    done=0
    for j in range(32):
        l,h,m,n=limits.T
        u,v=rangeq((l-19.4)/7.2,(h-19.4)/7.2,b,t)
        w,z=rangeq((m-60.3)/21.1,(n-60.3)/21.1,s,r)
        # Free hormone increases in total T and decreases in SHBG.
        margin=(a+u+w-F(h,m)) if side=='high' else (F(l,n)-a-v-z)
        ok=margin>1e-10
        done+=int(ok.sum())
        if ok.all():return done
        L=limits[~ok];A=L.copy();B=L.copy()
        i=2*(j%2)
        A[:,i+1]=B[:,i]=(L[:,i]+L[:,i+1])/2
        limits=np.vstack((A,B))
    raise ArithmeticError('Unresolved cells')
if __name__=='__main__':
    with open(root/'numbers.csv') as f:rows=list(csv.reader(f))[1:]
    print(len(rows),'checks over',sum(validate(row) for row in rows),'rectangles')
