"""Second numerical check. Requires statsmodels, in addition to core packages.
Checks coefficients by a different optimizer and parametrization. Compares a
closed-form leave-one-out formula with explicit refits for T15.
"""
import argparse
import numpy as np
import statsmodels.api as sm
from common import load,interaction_fit,line,part
from forecast import calibration,loss

p=argparse.ArgumentParser()
p.add_argument('--workbook')
v=load(p.parse_args().workbook)
for name,x in [('unmodified stance',v.stance),('screened stance',v.screen),
               ('proxy stance',v.proxy),('double support',v.ds),('cadence',v.cad)]:
    ok=np.isfinite(v.wheel+x)
    # Separate intercept and slope at every visit, zero cross-visit restrictions.
    design=np.column_stack([v.design,v.design*x[:,None]])[ok]
    m=sm.MixedLM(v.wheel[ok],design,v.group[ok]).fit(method='powell',reml=True,disp=False)
    assert m.converged
    slopes=m.fe_params[3:]
    other=interaction_fit(x,v)
    target=other.b[1]+np.array([0.,other.b[5],other.b[4]])
    assert np.max(abs(slopes-target))<.002
    line(name,*slopes)
x=part(v.stance,0)
w0=part(v.wheel,0)
X=sm.add_constant(x)
fit=sm.OLS(w0,X).fit()
loo=w0-fit.resid/(1-fit.get_influence().hat_matrix_diag)
assert np.allclose(loo,calibration(x,w0,np.arange(len(w0))))
for j in (1,2):
    y=part(v.wheel,j)
    use=np.isfinite(y)
    line('T15 baseline-only calibration, visit, MAE, RMSE, bias',6*j,*loss(loo[use],y[use]))
