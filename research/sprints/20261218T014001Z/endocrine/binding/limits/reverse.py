"""H03h. Necessary moment conditions under a common binding model.
A sensitivity calculation involving two different methods of measuring free T.
"""
from pathlib import Path
from math import sqrt
from itertools import product
import csv
from scipy.optimize import brentq
root=Path(__file__).resolve().parent
def check(alb,k=1.,scale=1.,spread=21.15):
    # All moments in nmol/L. Use upper total T, lower f and upper empirical SD(f).
    # Table 2 baseline groups have equal n. Allow either within-arm SD convention.
    conv=28.84244
    mt=626.5/conv
    f=(13.85-.05)*scale/conv
    s=scale*sqrt((4.85**2+5.25**2)/2+(1.4/2)**2)/conv
    A=1+36000*alb/69000
    # Occupancy w=kf/(1+kf). Exact Taylor remainder and f>=0.
    w=k*f/(1+k*f)-k*k*s*s/(1+k*f)**2
    sw=k*s/(1+k*f)
    residue=mt-A*f
    assert w>0 and sw>0 and residue>0
    return dict(albumin_lower_bound=alb,affinity=k,free_multiplier=scale,sd_S_limit=spread,
                min_mean_occupancy=w,sd_occupancy_limit=sw,max_weighted_S=residue/w,
                max_mean_S=(residue+spread*sw)/w,min_sd_for_mean_60_25=max(0,(60.25*w-residue)/sw),
                total_T_min_if_Ulm=(A*f+60.25*w-spread*sw)*conv)
def main():
    rows=[]
    for alb,k,spread in product([30.,35.,43.],[.8,1.,1.2],[21.15,32.,45.]):
        for scale in [.8,.9,1.]:
            rows.append(check(alb,k,scale,spread))
    with open(root/'reverse.csv','w')as f:
        w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
    for alb in (30,35,43):
        v=check(alb)
        target=brentq(lambda x:check(alb,scale=x)['max_mean_S']-60.25,.45,1.15)
        print(alb,v['max_weighted_S'],v['max_mean_S'],v['min_sd_for_mean_60_25'],target)
if __name__=='__main__':main()
