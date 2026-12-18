"""B08l. Numerical feasibility certificates for both comparisons on a common set of moments.
The certificates concern continuous moments. They are not estimates of unreported precision.
"""
import numpy as np
from scipy.stats import ttest_ind_from_stats
from scipy.optimize import least_squares
from scipy.special import stdtr
from aggregate import save,get,pool,decode
from unpaired import reported,ET,re
def solve(y,no,c,total,p1,p2):
    x=np.array([v[1:3] for v in [y,no,c]]).ravel()
    e=np.repeat([v[3] for v in [y,no,c]],2)
    l1,h1=reported(p1);l2,h2=reported(p2)
    def test(a,b,n,c,d,m):
        s=b*b/n;k=d*d/m
        return 2*stdtr((s+k)**2/(s*s/(n-1)+k*k/(m-1)),-abs(a-c)/np.sqrt(s+k))
    def values(z):
        ay,sy,an,sn,ac,sc=x+z*e
        m=(20*ay+89*an)/109
        s=np.sqrt((19*sy**2+88*sn**2+20*89*(ay-an)**2/109)/108)
        return np.array([m,s,test(m,s,109,ac,sc,21),test(ay,sy,20,an,sn,89)])
    target=np.array([total[1],total[2],(l1+h1)/2,(l2+h2)/2])
    delta=np.array([total[3],total[3],(h1-l1)/2,(h2-l2)/2])
    def normalized(z):
        v=(values(z)-target)/delta
        # A one-sided printed threshold has no nonzero lower endpoint.
        if p1.startswith("<"):v[2]=max(0.,v[2])
        if p2.startswith("<"):v[3]=max(0.,v[3])
        return v
    def error(z):
        v=normalized(z)
        return v-np.clip(v,-.997,.997)
    rng=np.random.default_rng(77)
    for i in range(12):
        z0=np.zeros(6) if not i else rng.uniform(-.9,.9,6)
        fit=least_squares(error,z0,bounds=(-.999,.999),gtol=1e-12,ftol=1e-12,xtol=1e-12,max_nfev=350)
        z=fit.x
        margin=1-max(abs(z).max(),abs(normalized(z)).max())
        if margin>1e-6:
            groups=[tuple([n,*q]) for n,q in zip([20,89,21],(x+e*z).reshape(3,2))]
            g=pool((*groups[0],0,True),(*groups[1],0,True))
            full=(109,g['mean'],g['sd'])
            p=lambda u,v:ttest_ind_from_stats(u[1],u[2],u[0],v[1],v[2],v[0],equal_var=False).pvalue
            assert l1<p(full,groups[2])<h1 and l2<p(groups[0],groups[1])<h2
            assert abs(full[1]-total[1])<total[3] and abs(full[2]-total[2])<total[3]
            return margin
    return 0.
def main():
    tables=ET.fromstring(get(0)).findall('.//table')
    rows=[]
    for k in [3,4]:
        index=0
        for row in tables[k-1].findall('.//tr'):
            cells=[re.sub(r'\s+','',''.join(v.itertext())) for v in row if v.tag=='td']
            if len(cells)!=7 or '±' not in cells[1]:continue
            index+=1
            a,c,y,n=[decode(cells[idx],nn) for idx,nn in [(1,109),(2,21),(4,20),(5,89)]]
            margin=solve(y,n,c,a,cells[3],cells[6])
            rows.append(dict(table=k,measure_index=index,feasible=bool(margin),slack_fraction=margin))
    save('joint',rows)
if __name__=='__main__':main()
