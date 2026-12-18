"""Necessary LD for a selected distant association to disappear.
A sensitivity calculation under compatible OLS with harmonized alleles.
"""
import math,sys
from scipy import optimize,stats
import numpy as np
import openpyxl
from paired import load,subset,IDS,SITES

def calc(cache,book):
    x=load(cache,'olink')
    alt=x[(IDS[0],SITES[1385699])]
    far=x[(IDS[0],'X_54404242_T_C')]
    w=openpyxl.load_workbook(book,read_only=True,data_only=True)
    def get(k,i):
        return next(w.worksheets[k].iter_rows(min_row=i,max_row=i,values_only=True))
    c=get(5,8631)
    t=get(10,1789)
    assert c[4]=='chrX:66605144:C:T' and t[4]=='chrX:54404242:T:C'
    n=np.array(get(1,4)[2:6])
    p,q=np.array(c[11:15]),np.array(t[11:15])
    # Reverse sign at missense marker to orient both markers to higher reading (genomic C).
    print('allocated',n,n.sum(),'C frequencies at anchor and distant',p,q)
    xx=n @ (q*(1-q))
    yy=n @ (p*(1-p))
    cap=n @ (np.minimum(p,q)-p*q)
    unassigned=1889-int(n.sum())
    print('max covariance, numerator basis',cap,'xx',xx,'yy',yy)
    print('max slope',cap/xx,'max correlation',cap/math.sqrt(xx*yy),'max slope by group',(np.minimum(p,q)-p*q)/(q*(1-q)))
    # Worst-case arbitrary extra stratum adds variance u/4 at most, with cov <= var(X).
    print('outer slope including extra stratum',(cap+unassigned*.25)/(xx+unassigned*.25))
    def partial(d,r):
        return d/math.sqrt(d*d+r)
    for r in [alt,far]:
        z=r['beta']/r['se']
        df=optimize.brentq(lambda d:stats.t.logsf(abs(z),d)+np.log(2)-np.log(r['p']),1200,2500)
        print('df',df)
    df=1859
    a=partial(-alt['beta']/alt['se'],df)
    b=partial(far['beta']/far['se'],df)
    def t_given(r):
        re=(b-a*r)/math.sqrt((1-a*a)*(1-r*r))
        return re*math.sqrt((df-1)/(1-re*re))
    print('T ratio using inverse genotype sign at anchor',a,b,'r at zero',b/a)
    print('required simple slope',far['beta']/(-alt['beta']),'projection ceiling',-alt['beta']*cap/xx)
    for alpha in [.05,5e-8,1e-11]:
        cutoff=stats.t.isf(alpha/2,df-1)
        req=optimize.brentq(lambda r:t_given(r)-cutoff,0,b/a)
        print('lower positive r required for P >=',alpha,req)
    # Variances under the selected centered reference model can also be
    # recovered here from their variance.py model scales times inferred SS.
    def ss(v):
        return 1/(df*v['se']**2+v['beta']**2)
    xi=ss(far)*.365425
    yi=ss(alt)*.430036
    rho=(.106627/(-alt['beta']))*math.sqrt(xi/yi)
    for r in [0,rho,cap/math.sqrt(xx*yy),b/a]:
        print('r',r,'t',t_given(r),'nominal P',2*stats.t.sf(abs(t_given(r)),df-1))

if __name__=='__main__':calc(*sys.argv[1:])
