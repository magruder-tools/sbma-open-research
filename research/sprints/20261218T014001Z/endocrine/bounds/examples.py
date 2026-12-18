"""H07. Synthetic probability distributions. Verify existence, not reconstruction.
Only aggregate summaries leave this script. The shapes are deliberately artificial.
"""
from fractions import Fraction as Q
import csv
from itertools import product
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import ttest_ind_from_stats,fisher_exact
root=Path(__file__).resolve().parent
target=np.array([16.249,4.84,82.651,4.449,3.551,43.849])
table=np.array([16.2,4.8,82.7,4.4,3.6,43.8])
def certificate(w,q,k):
    # Rational atoms are algebraic devices. No input data beyond Table 2.
    x=list(map(lambda t:Q(format(t,'.9f')),q[:4]))
    z=list(map(lambda t:Q(format(t,'.9f')),q[4:]))
    y=[b/a for a,b in zip(x,z)]
    w=list(map(int,w))
    assert min(x+y)>0 and sum(w)==60 and min(w)>0
    assert sum(v for v,u in zip(w,z) if u>138)==k and Q(138) not in z
    for field,u,s in zip([x,y,z],table[:3],table[3:]):
        m=sum(a*b for a,b in zip(w,field))/60
        v=sum(a*(b-m)**2 for a,b in zip(w,field))/59
        assert abs(m-Q(str(u)))<Q(1,20)
        assert (Q(str(s))-Q(1,20))**2<v<(Q(str(s))+Q(1,20))**2

def artificial(k):
    for last in (True,False):
        if not k and last:continue
        for small in (6,9,8,7,5,11,4,3,10,13):
            for r in ([k-int(last)] if k else [20,13,17,27,9,11,23,30,35,40]):
                if r<1:continue
                w=np.array([small,59-r-small,r,1])
                idx=np.array([False,False,bool(k),last])
                start=np.r_[6.,17.,19.,5.,np.where(idx,[0,0,138.1,143.],[1.,70.,135.,92.])]
                lower=np.r_[np.repeat(0.5,4),np.where(idx,138.001,.01)]
                upper=np.r_[np.repeat(60,4),np.where(idx,450.,137.999)]
                def fun(q):
                    x,z=np.split(q,2)
                    a=np.array([x,z/x,z]);m=a @ w/60
                    return np.r_[m,np.sqrt(((a-m[:,None])**2 @ w)/59)]
                sol=least_squares(lambda q:(fun(q)-target)/.05,start,bounds=(lower,upper),
                       gtol=1e-8,ftol=1e-12,xtol=1e-12,max_nfev=350)
                a=fun(sol.x)
                if abs(a-target).max()<.00005:
                    certificate(w,sol.x,k)
                    return a
    return None

def scenarios():
    for k in range(20):
        w=artificial(k)
        if k in (0,19):assert w is not None
        row=dict(count=k,verified_example=w is not None,
            p_fisher_two_sided=fisher_exact([[26,47],[k,60-k]]).pvalue)
        for i,name in enumerate(('T','LH','ASI')):
            row[name+'_mean']=w[i] if w is not None else None
            row[name+'_sd']=w[i+3] if w is not None else None
            if w is not None:
                p=ttest_ind_from_stats([19.24,6.844,135.17][i],[7.06,3.552,99.6][i],73,
                                   w[i],w[i+3],60,equal_var=(i<2)).pvalue
                row[name+'_p']=p
                assert abs(p-[.005,.0015,.0001][i])<[.0005,.00005,.00005][i]
            else:row[name+'_p']=None
        yield row
def tests():
    # Rounding corners only. For pooled variances the extremes give exact bounds
    # under the fixed counts because the gap is positive throughout each box.
    for name,x,s,y,h,r in [('T',19.2,7.1,16.2,4.4,.05),('LH',6.84,3.6,4.8,3.6,.005),
                             ('ASI',135.17,99.6,82.7,43.8,.005)]:
        for pooled in [True,False]:
            def p(a,b,c,d):
                return ttest_ind_from_stats(x+r*a,s+.05*b,73,y+.05*c,h+.05*d,60,equal_var=pooled).pvalue
            corners=[p(*q) for q in product([-1,1],repeat=4)]
            yield dict(measure=name,pooled=pooled,nominal=p(0,0,0,0),
                       min_corner=min(corners),max_corner=max(corners))
if __name__=='__main__':
    for output,source in [('examples',scenarios),('tests',tests)]:
        rows=list(source())
        with open(root/(output+'.csv'),'w') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
