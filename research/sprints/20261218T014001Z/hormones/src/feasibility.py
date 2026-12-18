"""Generate mathematical existence checks for B06. No observed person-level inputs.
The only outputs are constraint summaries. A failed search cannot prove infeasibility.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
os.environ['MKL_NUM_THREADS']='1'
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

OUT=Path(sys.argv[1] if len(sys.argv)==2 else 'results')
OUT.mkdir(parents=True,exist_ok=True)


def solve(k,d):
    # Construct freely chosen high/low sets for an existence demonstration.
    # The unknown pairing of the two analytes is explicitly variable.
    # k=0 discards the ASI moments. k=2 or 26 treats them as mass products.
    assert k in (0,2,26)
    ht=np.arange(29)<6
    hl=np.zeros(28,bool)
    if k==0:
        hl[6:14]=True
    else:
        hl[:2]=True
        hl[6:12]=True
    hp=np.zeros(28,bool)
    if k==2: hp[:2]=True
    if k==26:
        hp[:]=True
        hp[12:14]=False
    lower=np.r_[np.where(ht,7.42,2.411),np.where(hl,8.62,2.591)]
    upper=np.r_[np.where(ht,10.48,7.38),np.where(hl,14.599,8.58)]
    for j,v in [(0,10.5),({0:6,2:28,26:12}[k],2.41),
                (29+(14 if k==0 else 12),2.59),(29+(6 if k==0 else 1),14.6)]:
        lower[j]=upper[j]=v
    lower_x=np.where(hp,39.835,0)
    upper_x=np.where(hp,137.97,39.766)
    weights=np.array([25.,100.,40.,200.,500.,14000.])
    # Allow tiny shifts within the reported rounding intervals in the lower-bound case.
    mt,ml,mx,st,sl,sx=(5.593,7.913,44.558,2.067,3.017,25.92) if k==2 else (5.59,7.91,44.6,2.07,3.02,25.9)
    def objective(y):
        t,l=y[:29],y[29:]
        x=t[:-1]*l
        a,b,c=t-mt,l-ml,x-mx
        r=np.array([a.sum(),a@a-(29-d)*st**2,b.sum(),b@b-(28-d)*sl**2,c.sum(),c@c-(28-d)*sx**2])/weights
        if not k:r[4:]=0
        h=r/weights
        violation=np.minimum(0,x-lower_x)+np.maximum(0,x-upper_x)
        gx=h[4]+2*h[5]*c+violation/1600
        gt=h[0]+2*h[1]*a
        gt[:-1]+=gx*l
        gl=h[2]+2*h[3]*b+gx*t[:-1]
        return r@r+violation@violation/1600, 2*np.concatenate((gt,gl))
    # Independent constraint checks after optimization, evaluated on eight-decimal values.
    def verify(y):
        y=np.round(y,8)
        t,l=y[:29],y[29:]
        x=t[:-1]*l
        m=np.array([t.mean(),t.std(ddof=d),l.mean(),l.std(ddof=d),x.mean(),x.std(ddof=d)])
        e=abs(m-[5.59,2.07,7.91,3.02,44.6,25.9])/[.005,.005,.005,.005,.05,.05]
        if max(e[:6 if k else 4])>=1:return None
        if (t.min(),t.max(),l.min(),l.max()) != (2.41,10.5,2.59,14.6):return None
        if (t>7.4).sum()!=6 or (l>8.6).sum()!=8:return None
        if (x>=138).any():return None
        if any((x*f>=138).sum()!=k for f in (3.467,3.47)):return None
        return [d, 'unconstrained_product' if k==0 else 'mass_product',
                *m, int((t>7.4).sum()),int((l>8.6).sum()),'yes',int((x>=138).sum()),
                k,float(np.corrcoef(t[:-1],l)[0,1])]
    rng=np.random.default_rng(53)
    for trial in range(60):
        y=lower+(upper-lower)*rng.uniform(size=57)
        result=minimize(objective,y,jac=True,method='L-BFGS-B',bounds=list(zip(lower,upper)),
                        options=dict(ftol=1e-15,gtol=1e-11,maxiter=900))
        ok=verify(result.x)
        if ok is not None:return ok
    raise RuntimeError(f'No numerical witness found in this run for {k=}, {d=}')


if __name__=='__main__':
    rows=[solve(k,d) for d in (1,0) for k in (0,2,26)]
    with (OUT/'feasibility.csv').open('w',newline='') as f:
        c=csv.writer(f,lineterminator='\n')
        c.writerow('ddof scope synthetic_T_mean synthetic_T_sd synthetic_LH_mean synthetic_LH_sd synthetic_mass_mean synthetic_mass_sd T_high LH_high all_four_range_endpoints_met mass_at_least_138 SI_at_least_138 synthetic_T_LH_r'.split())
        for row in rows:
            c.writerow([f'{v:.7f}' if isinstance(v,float) else v for v in row])
