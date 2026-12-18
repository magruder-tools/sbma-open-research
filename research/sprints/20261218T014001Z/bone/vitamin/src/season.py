"""B09c. Deterministic constraints from the reported aggregate margins. No survey data needed.
Kawase et al., PMC12676183, Table 3, Supplementary Table 1 and Results p. 5.
"""
from math import comb,sqrt
from scipy.stats import t
from scipy.optimize import minimize_scalar
import numpy as np
from sample import save
def tables(cells,n):
    total=comb(sum(cells),n)
    for w in range(min(cells[1],n)+1):
        for s in range(min(cells[2],n-w)+1):
            a=n-w-s
            if a>cells[0]:continue
            yield np.array([a,w,s]),comb(cells[0],a)*comb(cells[1],w)*comb(cells[2],s),total
def summary(a,b,sd,delta):
    n,m=sum(a),sum(b)
    p=a/n;q=b/m
    v=p-q
    A=np.diag(a)-np.outer(a,a)/n
    B=np.diag(b)-np.outer(b,b)/m
    K=A+B
    w=np.linalg.pinv(K) @ v
    k=v @ w
    assert abs(k-v[1:] @ np.linalg.solve(K[1:,1:],v[1:]))<1e-10
    ss=[(n-1)*sd[0]**2,(m-1)*sd[1]**2]
    W=sum(ss)
    shift=sqrt(k*W)
    separate=sum(sqrt(r*(w @ z @ w)) for r,z in zip(ss,[A,B]))
    assert delta>shift and separate<=shift+1e-10
    variance_factor=1/n+1/m+k
    df=n+m-4
    # Check the group coefficient's variance factor in the full four-column design.
    X=np.array([[1.,g,winter,summer] for g in [0,1] for winter,summer in [(0,0),(1,0),(0,1)]])
    XTX=X.T @ (np.r_[a,b][:,None]*X)
    assert abs(np.linalg.inv(XTX)[1,1]-variance_factor)<1e-10
    tmin=sqrt((delta**2-k*W)*df/(W*variance_factor))
    def statistic(z):
        return (delta-z)/sqrt((W-z*z/k)/df*variance_factor)
    num=minimize_scalar(statistic,bounds=(-shift,shift),method='bounded')
    assert abs(num.fun-tmin)<1e-6 and abs(statistic(k*W/delta)-tmin)<1e-9
    # Verify via a weighted full least-squares fit for the unrestricted pooled extremal direction.
    u=-W/delta*w
    yy=np.r_[u-p @ u,u-q @ u+delta]
    beta=np.linalg.lstsq(X*np.sqrt(np.r_[a,b])[:,None],yy*np.sqrt(np.r_[a,b]),rcond=None)[0]
    assert abs(beta[1]-(delta-k*W/delta))<1e-9
    return dict(s1=sd[0],s2=sd[1],gap=delta,W=W,k=k,pooled_bound=shift,
                separate_bound=separate,remaining=delta-shift,df=df,min_t=tmin,
                p_upper=2*t.sf(tmin,df))
def standardize(a,b):
    for name,target in [('SBMA',a/sum(a)),('control',b/sum(b)),('pooled',(a+b)/sum(a+b)),('calendar',np.array([.5,.25,.25]))]:
        L=[sd*sqrt((sum(c)-1)*np.sum((target-c/sum(c))**2/c)) for sd,c in [(5.75,a),(4.95,b)]]
        yield dict(target=name,SBMA_bound=L[0],control_bound=L[1],combined=sum(L),remaining=3.9-sum(L))
def history(a):
    # Require a downward association for the history-positive group.
    # Maximum over winter <= spring/autumn <= summer, with a specified range.
    Z=list(tables(a,20))
    assert len(Z)==231 and sum(m for u,m,t in Z)==Z[0][2]
    for gap in [2.5,2.6]:
        for width in [2,3,4,5,6,8,10]:
            count=weight=anycount=anyweight=0
            for x,m,total in Z:
                d=x/20-(a-x)/89
                ordered=max(d[1],-d[2],0.)
                free=.5*sum(abs(d))
                if ordered*width>=gap-1e-12:
                    count+=1;weight+=m
                if free*width>=gap-1e-12:
                    anycount+=1;anyweight+=m
            yield dict(gap=gap,season_range=width,n_tables=len(Z),
                n_ordered=count,fraction_if_exchangeable=weight/total,
                n_free=anycount,free_if_exchangeable=anyweight/total)
def artificial(a):
    # Constructed aggregate stress test. All parameters were selected after seeing margins.
    g=np.array([[7,12,1],[56,13,20]])
    assert np.array_equal(g.sum(axis=0),a)
    n=g.sum(axis=1)
    m=np.array([13.24,15.84]);s=np.array([4.2,5.9])
    w=g[:,1]/n
    R=(m[1]-m[0])/(w[0]-w[1])
    b=m[0]+w[0]*R
    u=np.array([b,b-R,b])
    assert np.allclose(g @ u/n,m) and 0<u.min()<u.max()<20
    ss=(n-1)*s**2-(((u[None,:]-m[:,None])**2)*g).sum(1)
    assert min(ss)>0
    # Within the 12 winter observations in the history group put equal mass on two points.
    # Split the 56 spring/autumn observations outside that group into 20 high and 36 low.
    # These artificial distributions also allow the reported deficiency count.
    nlow=[6,36];nhigh=[6,20]
    below=int(n.sum())
    for k,j in [(0,1),(1,0)]:
        h,l=nhigh[k],nlow[k]
        assert g[k,j]==h+l
        hi=u[j]+sqrt(ss[k]*l/(h*(h+l)))
        lo=u[j]-sqrt(ss[k]*h/(l*(h+l)))
        assert lo>0 and lo<20 and abs(h*(hi-u[j])+l*(lo-u[j]))<1e-8
        assert abs(h*(hi-u[j])**2+l*(lo-u[j])**2-ss[k])<1e-8
        if hi>=20:below-=h
    M=n @ m/n.sum()
    S=sqrt((np.sum((n-1)*s**2)+n @ ((m-M)**2))/(n.sum()-1))
    assert round(M,1)==15.4 and round(S,1)==5.7 and below==89
    return dict(assumed_winter_history=12,assumed_winter_other=13,season_range=R,
        common_winter=u[1],common_other=u[0],pooled_mean=M,pooled_sd=S,below20=below,
        adjusted_gap=0.,winter_tail=sum(m for x,m,total in tables(a,20) if x[1]>=12)/comb(109,20))
def main():
    a=np.array([63,25,21]);b=np.array([13,5,3])
    Z=list(tables(a+b,21))
    obs=next(m for x,m,t in Z if np.array_equal(x,b))
    p=sum(m for x,m,t in Z if m<=obs)/Z[0][2]
    assert sum(m for x,m,t in Z)==Z[0][2]
    save('season_linear',[dict(fisher_p=p,**summary(a,b,s,d))for s,d in [([5.7,4.9],4.),([5.75,4.95],3.9)]])
    save('season_targets',list(standardize(a,b)))
    save('season_history',list(history(a)))
    save('season_example',[artificial(a)])
if __name__=='__main__':main()
