"""Numerically find simple global bounds, to be verified independently by exact inequalities."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
here=Path(__file__).resolve().parent
def candidates():
    t,s=np.meshgrid(np.linspace(8.3,36.7,81),np.linspace(23.25,97.5,81))
    t=t.ravel();s=s.ravel()
    # Use ordinary moment scales. Final checks separately include rounding and unit bounds.
    a=(t-19.4)/7.2; b=(s-60.3)/21.1
    v=np.vstack([np.ones_like(a),a,b,a*a,b*b])
    target=np.array([1,0,0,28/29,28/29])
    for alb,mass,ks in [(43,69000,1),(43,66500,1),(35,69000,1),(50,69000,1),
                          (43,69000,.8),(43,69000,1.2),(30,69000,1),(55,69000,1)]:
        N=1+36000*alb/mass
        B=N+ks*(s-t)
        F=2*t/(B+np.sqrt(B*B+4*N*ks*t))
        for tag,direction in [('high',1),('low',-1)]:
            ans=linprog(direction*target,A_ub=-direction*v.T,b_ub=-direction*F,
                bounds=(None,None),method='highs')
            assert ans.success
            q=ans.x.copy()
            q[0]+=direction*.0002
            yield dict(albumin=alb,mass=mass,affinity=ks,side=tag,
                       **dict(zip(['c','t','s','tt','ss'],q)))
if __name__=='__main__':
    pd.DataFrame(list(candidates())).to_csv(here/'numbers.csv',index=False,float_format='%.8f')
