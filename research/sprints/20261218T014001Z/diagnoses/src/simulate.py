"""G11f. Numerical sensitivity to correlated codes. Synthetic aggregate groups only."""
from data import raw,N,np,save
from mix import calibrate,grid
from scipy.stats import binom
def probability(name,profile,x,target):
    # Wilson bounds quantify only Monte Carlo error for the specified simulation.
    n=len(x);a=int((x>=target).sum());p=a/n;z=1.96
    mid=(p+z*z/(2*n))/(1+z*z/n)
    r=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return dict(profile=profile,outcome=name,n=n,target=target,null_mean=np.mean(x),se_mean=x.std(ddof=1)/n**.5,
                sd=x.std(ddof=1),hits=a,probability=p,mc_lo=mid-r,mc_hi=mid+r)
def test(K,profile,w,X,seed):
    # Simulate counts under independent draws of people. Conditional on the vector of
    # burden-class frequencies, all columns use independent binomial draws.
    rng=np.random.default_rng(seed)
    codes=K.index;pre=K.to_numpy()/N
    include=K.to_numpy()>=700
    rare=binom.sf(4,106,pre[~include]).sum()
    assert rare<.0001
    common=pre[include]*106>=5
    R=codes[include].str[0].isin(['R','Z'])
    P=X[:,include]
    results=[]
    batch=250
    for k in range(400):
        m=rng.multinomial(106,w,size=batch)
        n=np.zeros((batch,P.shape[1]),dtype=np.int16)
        for i,u in enumerate(w):
            if u>0 and np.any(m[:,i]):n+=rng.binomial(m[:,i,None],P[i][None,:]).astype(np.int16)
        hit=n>=5
        y=n*hit
        results.append(np.column_stack([hit.sum(axis=1),y.sum(axis=1),n[:,common].sum(axis=1),
           hit[:,~common].sum(axis=1),y[:,~common].sum(axis=1),y[:,R].sum(axis=1),y[:,~R].sum(axis=1),
           y[:,R&~common].sum(axis=1),y[:,~R&~common].sum(axis=1)]))
    h,y,c,z,t,r,o,u,v=np.vstack(results).T
    assert len(h)==100000 and (t==u+v).all() and (y==r+o).all()
    fit=(c>=398)&(c<=410)
    href=binom.sf(4,106,pre[include]).sum()
    yref=(106*pre[include]*binom.sf(3,105,pre[include])).sum()
    for a,mu in [(h,href),(y,yref),(c,106*pre[include][common].sum())]:
        assert abs(a.mean()-mu)<5*a.std()/np.sqrt(len(a))
    for name,col,cut in [('eligible',h,84),('retained_pairs',y,663),('common_ungated',c,398),
        ('low_eligible',z,43),('low_retained',t,265),('RZ',r,282),('other',o,381),
        ('low_RZ',u,130),('low_other',v,135)]:
        yield probability(name,profile,col,cut)
        if name!='common_ungated':
            yield probability(name+'_given_common_range',profile,col[fit],cut)
    print(profile,round((h>=84).mean(),6),round((y>=663).mean(),6),int(fit.sum()),round((t[fit]>=265).mean(),6),flush=True)
def main():
    _,K=raw()
    curves=[];pars=[];tab=[]
    for j,m in enumerate(['central','lower','higher']):
        w,X,h=calibrate(K.to_numpy()/N,m)
        w=np.maximum(w,0);w/=w.sum()
        curves.append(h)
        pars.extend(dict(profile=m,mean_codes=a,weight=b) for a,b in zip(grid,w))
        tab.extend(test(K,m,w,X,19402+j))
    save('fit_checks',curves)
    save('profiles',pars)
    save('simulated',tab)
if __name__=='__main__':main()
