#!/usr/bin/env python3
"""W06c | Optional aggregate change histogram feasibility. NumPy, SciPy >=1.9.
Only feasibility flags are produced. No subject-level or linked values.
"""
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint

# K106 printed pp.66,69,71. Placebo rounded mean, sample SD, extremes,
# quartiles (lower, median, upper). Denominator 42 for each.
ROWS=[
    ('F',-1.42,14.026,-45,55,-5,-1.5,1.5),
    ('SWAL-QOL',-1.12,7.068,-16,18,-5,-1,3),
    ('SDQ',1.02,4.458,-6,19,-1,1,3)]

def check(row):
    name,m,s,lo,hi,q1,med,q3=row
    n=42
    scale=2 if name=='F' else 1
    z=np.arange(lo*scale,hi*scale+1)/scale
    terms=[]
    def add(x,a=0,b=n):
        terms.append(LinearConstraint(x,a,b))
    add(z*0+1,n)
    add(z==lo,1)
    add(z==hi,1)
    sums=list(range(int(np.ceil(n*(m-.005)*scale)),int(np.floor(n*(m+.005)*scale))+1))
    if len(sums)!=1:
        raise ValueError('Recheck print precision')
    total=sums[0]/scale
    add(z,total,total)
    add(z*z,(n-1)*(s-.0005)**2+total**2/n,(n-1)*(s+.0005)**2+total**2/n)
    if name=='F':
        # K101 Table 2.7.3.3-32. Placebo treatment-end cutoff counts.
        for c,nc in [(-5,12),(-4,12),(2.5,10),(6.5,3)]:
            add(z<=c if c<0 else z>=c,nc,nc)
    # Feasibility of a center pair with one zero, giving exactly 21
    # changes in the selected direction. Use quartile order positions
    # 11 and 32 (empirical distribution with averaging at integer nq).
    for pos,x in [(11,q1),(21,min(0,2*med)),(22,max(0,2*med)),(32,q3)]:
        add(z<=x,pos)
        add(z>=x,n+1-pos)
    res=milp(np.zeros(len(z)),integrality=1,bounds=Bounds(0,n),constraints=terms,
             options={'time_limit':30})
    assert res.success
    counts=np.rint(res.x)
    assert abs(np.dot(counts,z)/n-m)<=.005001
    sd=np.sqrt((np.dot(counts,z*z)-total**2/n)/(n-1))
    assert abs(sd-s)<=.000501
    assert int(np.dot(counts,z>0 if med>0 else z<0))==21
    print(name,'marginal histogram with half in selected direction passes checks')

if __name__=='__main__':
    for row in ROWS:
        check(row)
