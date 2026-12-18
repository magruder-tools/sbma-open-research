"""W14a,d,h. Test how much can be attributed to the first four domains alone."""
from study import *
from scipy.optimize import linprog
from scipy.stats import t
def projection():
    p,m=np.array(W)
    P,M=5.7,-6.5
    a=max(-m[p>0]/p[p>0]);b=max(-p[m>0]/m[m>0])
    assert min(m+a*p)>-1e-7 and min(p+b*m)>-1e-7
    for tag,u,v in [('P',1,0),('M',0,1),('P minus M',1,-1),('M plus aP',a,1),('P plus bM',1,b)]:
        estimate=u*P+v*M
        for rho in (-1,-.75,-.5,0,.5,1):
            variances=[]
            for (pair,n) in zip(diff,[22,21]):
                x,y=[j[1] for j in pair]
                variances.append(((x*u)**2+(y*v)**2+2*rho*x*u*y*v)/n)
            se=sqrt(sum(variances))
            df=sum(variances)**2/(variances[0]**2/21+variances[1]**2/20)
            yield dict(label=tag,u=u,v=v,rho=rho,contrast=estimate,se=se,df=df,naive_p=2*t.sf(abs(estimate)/se,df))
def offsets():
    for tag,indices in [('all',list(range(8))),('physical only',[0,1,2,3]),('last four',[4,5,6,7]),('last two fixed',list(range(6)))]:
        z=np.array(W)[:,indices];k=len(indices)
        a=np.c_[np.r_[np.eye(k),-np.eye(k)],-np.ones(2*k)]
        sol=linprog([0]*k+[1],a,np.zeros(2*k),np.c_[z,np.zeros(2)],[5.7,-6.5],bounds=[(None,None)]*k+[(0,None)])
        assert sol.success
        yield dict(scenario=tag,minimum_largest_absolute_change_contrast=sol.fun)
def variability(D):
    p,m=np.array(W)
    # For a subset the residual sum of squares cannot increase.
    # SD of a sum is bounded by the sum of the separate SDs.
    for a,n in [(0,22),(1,21)]:
        sd=np.array([sum((D[a,v,i].sd+.055)*sqrt((D[a,v,i].n-1)/(n-1)) for v in (0,24)) for i in range(8)])
        for lam in [0.,*(-m[:4]/p[:4])]:
            for tol in (0,.005,.01,.02):
                x=diff[a][1][1]-.055-abs(lam)*(diff[a][0][1]+.055)
                z=abs(m+lam*p)+tol*(1+abs(lam))
                mx=dot(z[:4],sd[:4])
                yield dict(arm=['placebo','active'][a],pairs=n,PCS_weight=lam,each_weight_error=tol,
                           required_sd_at_least=x,physical_sd_at_most=mx,
                           remaining_weighted_sd_at_least=max(0,x-mx))
if __name__=='__main__':
    save('variability',variability(ratings()))
    save('projections',projection())
    save('offsets',offsets())
