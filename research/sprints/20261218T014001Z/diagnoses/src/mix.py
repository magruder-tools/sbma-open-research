"""G11f. A synthetic one-factor dependence sensitivity fitted to S1, with S7 marginal prevalences.
No patient records or links. All output is aggregate and simulated.
"""
from data import N,raw,save,np
from scipy.optimize import minimize,linprog
from scipy.stats import norm,binom
from scipy.special import xlogy
mean=6820168/489727
zero=53735/489727
cut=[(3,.25),(9,.50),(19,.75),(5,zero+.25*(1-zero)),(10,zero+.5*(1-zero)),(21,zero+.75*(1-zero))]
grid=np.array([0,1,2,3,4,5.5,7,9,12,15,19,24,30,40,50,65,85,110],float)
def prior(M):
    q=np.sqrt(M[1:-1]*M[2:])
    x=np.r_[0,norm.cdf(np.log(q/10)/(np.log(21/5)/(2*norm.ppf(.75)))),1.]
    return np.r_[zero,(1-zero)*np.diff(x)]
def probs(w,M,p,nOther):
    # Logistic additive model: scalar burden levels and code intercepts.
    # Match the profile means and each visible marginal to numerical tolerance.
    h=np.r_[np.ones(len(p)),nOther]
    target=np.r_[p,(mean-p.sum())/nOther]
    a=M[:,None]/mean
    b=target/(1-target)
    for j in range(500):
        G=a*b;X=G/(1+G)
        v=X @ h
        a[1:,0]*=M[1:]/v[1:]
        G=a*b;X=G/(1+G)
        b*=target/(w @ X)
        if max(abs(v-M))<1e-10 and max(abs(w @ X-target))<1e-11:break
    else:raise ValueError('raking did not converge')
    return X
def distribution(X,nOther):
    # Exact probabilities for 0...21 distinct codes for each burden class.
    h=binom.pmf(np.arange(22)[None,:],nOther,X[:,-1:])
    for b in X[:,:-1].T:
        h[:,1:]+=b[:,None]*(h[:,:-1]-h[:,1:])
        h[:,0]*=1-b
    return h.cumsum(axis=1)
def findweights(M,cdf,base,mode):
    A=[];B=[]
    for k,t in cut:
        A.extend([cdf[:,k-1],-cdf[:,k]])
        B.extend([t-.00025,-t-.00025])
    Eq=np.array([np.ones(len(M)),M/mean,cdf[:,0]])
    F=np.array([1.,1.,zero])
    L=np.array(A);U=np.array(B)
    var=(M/mean)**2
    obj=var if mode=='lower' else -var
    res=linprog(obj,A_ub=L,b_ub=U,A_eq=Eq,b_eq=F,bounds=(0,None),method='highs')
    assert res.success,res.message
    if mode!='central':return res.x
    z=minimize(lambda x:xlogy(x,x/base).sum(),res.x,jac=lambda x:np.log(np.maximum(x,1e-18)/base)+1,
        method='SLSQP',bounds=[(0.,1.)]*len(M),constraints=[
            dict(type='eq',fun=lambda v:Eq @ v-F,jac=lambda v:Eq),
            dict(type='ineq',fun=lambda v:U-L @ v,jac=lambda v:-L)],
        options=dict(maxiter=1200,ftol=1e-11))
    assert z.success,z.message
    return z.x
def calibrate(p,mode):
    m=grid.copy();q=prior(m);nother=12262-len(p)
    assert nother>0 and mean>p.sum()
    # Start with Poisson profile sizes, then fit to the exact Bernoulli sum CDF.
    from scipy.stats import poisson
    D=poisson.cdf(np.arange(22)[None,:],m[:,None])
    w=findweights(m,D,q,mode)
    for j in range(30):
        P=probs(w,m,p,nother)
        D=distribution(P,nother)
        H=w @ D
        if abs(H[0]-zero)<1e-8 and all(H[k-1]<t<H[k] for k,t in cut):break
        w=findweights(m,D,q,mode)
    else:raise AssertionError('Failed quantile check')
    assert abs(w @ m-mean)<1e-7 and abs(w.sum()-1)<1e-8 and min(w)>-1e-10
    h=dict(profile=mode,mean=w @ m,sd=np.sqrt(w @ ((m-mean)**2+(P*(1-P)) @ np.r_[np.ones(len(p)),nother])),zero=H[0])
    for k,t in cut:
        h['q'+str(k)]=np.searchsorted(H,t)
        h['pre'+str(k)]=H[k-1];h['through'+str(k)]=H[k]
    h['max_error']=max(abs(w @ P[:,:-1]-p))
    return w,P[:,:-1],h
if __name__=='__main__':
    g,K=raw()
    for m in ('central','lower','higher'):
        w,P,h=calibrate(K.to_numpy()/N,m)
        print(m,{k:round(float(v),6) for k,v in h.items() if k!='profile' and not k.startswith(('pre','through'))})
        print(w.round(4))
