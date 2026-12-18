"""W15f. Sampling precision sensitivity using compatible *aggregate* histograms.
Comonotone coupling has a direct scalar formula. No outcome vectors or records are emitted.
"""
from appendix import *
from itertools import product
from scipy.stats import t
import numpy as np
def margins(c):
    allowed=fit(c,1,'two_then_one')
    for n1 in range(c.n+1):
        for n2 in range(c.n+1-n1):
            for n3 in range(c.n+1-n1-n2):
                h=(n1,n2,n3,c.n-n1-n2-n3)
                vals=[i+1 for i,v in enumerate(h) if v]
                if min(vals)!=c.lo or max(vals)!=c.hi:continue
                if (sum(v*i for i,v in enumerate(h,1)),sum(v*i*i for i,v in enumerate(h,1))) in allowed:
                    yield h
def freq(D,arm,v,z):
    a=D['all',v,z,arm];b=D['initial',v,z,arm]
    for h,j in product(margins(a),margins(b)):
        k=tuple(x-y for x,y in zip(h,j))
        if min(k)>=0:yield j,k
def arm_summary(group):
    n=sum(group[0])
    # Tail counts for all cutpoints on the four-point grade scale.
    h=np.array([[sum(g[k:]) for k in range(4)]for g in group])
    z=h.sum(axis=1)
    cov=np.array([[np.minimum.outer(x,y).sum() for x in h]for y in h],float)
    cov=(cov-np.outer(z,z)/n)/(n-1)
    assert np.linalg.eigvalsh(cov).min()>-1e-8
    scale=n*len(h)**2
    return z.sum()/(len(z)*n),n,np.trace(cov)/scale,cov.sum()/scale
def cases(D,arm,v,zs):
    for x in product(*[list(freq(D,arm,v,z)) for z in zs]):
        yield tuple(arm_summary(item) for item in zip(*x))
def main():
    D=film();out=[]
    for v in [12,24]:
        for label,zs in [('repeat',names[::2]),('pool',names[1::2])]:
            for j,tag in [(2,'zero_covariance_reference'),(3,'aligned_ranks')]:
                rows=[]
                for a,p in product(cases(D,'active',v,zs),cases(D,'placebo',v,zs)):
                    terms=a+p
                    delta=terms[0][0]-terms[1][0]-terms[2][0]+terms[3][0]
                    var=sum(x[j] for x in terms)
                    df=var**2/sum(x[j]**2/(x[1]-1) for x in terms)
                    se=sqrt(var);half=t.ppf(.975,df)*se
                    rows.append([delta,se,df,delta-half,delta+half,2*t.sf(abs(delta)/se,df)])
                lo=np.min(rows,axis=0);hi=np.max(rows,axis=0)
                out.append(dict(month=v,domain=label,assumption=tag,
                        configurations=len(rows),estimate_lo=lo[0],estimate_hi=hi[0],
                        se_lo=lo[1],se_hi=hi[1],df_lo=lo[2],df_hi=hi[2],
                        low_from=lo[3],low_to=hi[3],high_from=lo[4],high_to=hi[4],
                        p_from=lo[5],p_to=hi[5]))
    save('precision',out)
if __name__=='__main__':main()
