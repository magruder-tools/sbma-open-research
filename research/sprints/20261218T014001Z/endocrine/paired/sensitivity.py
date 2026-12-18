"""H02d and H06d. Fix survey targets, change reference shape, and vary synthetic dependence.
Optimization variables are masses of artificial bivariate distributions, without records.
"""
from reweight import *
from identity import log,sqrt,exp,norm
from scipy.stats import gamma
from scipy.integrate import quad
from scipy.optimize import linprog
from scipy.sparse import kron,eye,csr_matrix,vstack
def jackknife(d):
    ids,groups=cluster_design(d)
    for tag,mask in [('main',d.M),('no_rx',d.M&d.RXQ033.eq(2)),
                     ('case_range',d.M&d.Tnm.between(6.79,41.88)&d.LH.between(1.97,25.5)),
                     ('morning',d.M&d.PHDSESN.eq(0)&(d.fast>=8))]:
        q=arms['Italy_case']
        x,y,age,w=[v[mask].to_numpy() for v in (d.Tnm,d.LH,d.age,d.w)]
        psu=ids[mask.to_numpy()]
        A=np.column_stack([features(age,57.3,10.2),features(x,q.t,q.st),features(y,q.l,q.sl)])
        def evaluate(keep,w):
            p=calibrate(w[keep],A[keep],tol=1e-8)
            out=summarize(p,x[keep],y[keep],age[keep])
            return np.array([out[k]for k in keys]),1/(p @ p),p.max()
        keys=['mean','sd','paired_rate','independent_rate','within_age_decade_rate','excess','corr']
        first,eff,large=evaluate(np.full(len(x),True),w)
        qv=[];dv=[];wis=[];nes=[]
        for g in groups:
            wg=w.copy();wg[np.isin(psu,g)]*=len(g)/(len(g)-1)
            for j in g:
                b,ne,mw=evaluate(psu!=j,wg)
                qv.append((len(g)-1)/len(g)*(b-first)**2)
                dv.append(abs(b-first));wis.append(mw);nes.append(ne)
        for k,v,e,u in zip(keys,first,np.sqrt(np.sum(qv,axis=0)),np.max(dv,axis=0)):
            yield dict(group=tag,estimand=k,estimate=v,conditional_se=e,
                       max_deletion_effect=u,min_eff_n=min(nes),largest_weight=max(wis))
def shape():
    for name,g in arms.items():
        for threshold in [120,138]:
            aa=gamma((g.t/g.st)**2,scale=g.st**2/g.t)
            bb=gamma((g.l/g.sl)**2,scale=g.sl**2/g.l)
            p=quad(lambda x:aa.pdf(x)*bb.sf(threshold/x),0,np.inf,epsabs=1e-11)[0]
            p2=quad(lambda y:bb.pdf(y)*aa.sf(threshold/y),0,np.inf,epsabs=1e-11)[0]
            assert abs(p-p2)<1e-7
            yield dict(arm=name,threshold=threshold,independent_gamma=p)
def marginal(n,mean,sd,kind):
    q=(np.arange(n)+.5)/n
    if kind=='gamma':x=gamma.ppf(q,(mean/sd)**2)
    else:x=np.exp(norm.ppf(q)*sqrt(log(1+(sd/mean)**2)))
    z=(x-x.mean())/x.std()*sd+mean
    assert z.min()>0 and abs(z.mean()-mean)<1e-8 and abs(z.std()-sd)<1e-8
    return z
def transport(n,kind):
    # For a given synthetic marginal shape, every row and column has exactly mass 1/n.
    # Add equality constraints on first and second product moments in turn.
    g=arms['Italy_case']
    x=marginal(n,g.t,g.st,kind);y=marginal(n,g.l,g.sl,kind)
    prod=np.outer(x,y).ravel()
    F=(prod>138).astype(float)
    ones=csr_matrix(np.ones((1,n)))
    base=vstack((kron(eye(n),ones),kron(ones,eye(n)).tocsr()[:-1])).tocsr()
    rhs=np.full(2*n-1,1/n)
    A=base;b=rhs
    for j in range(4):
        if j in [1,2]:
            A=vstack((A,csr_matrix((prod/g.u)**j)))
            b=np.r_[b,1 if j==1 else 1+(g.su/g.u)**2]
        if j==3:
            A=vstack((A,csr_matrix((prod<=109.2).astype(float))))
            b=np.r_[b,.5]
        row=dict(n_bins=n,marginal_shape=kind,scenario=['margins','plus_product_mean','plus_product_sd',
             'plus_fraction_at_or_below_109_2'][j],independent_rate=F.mean())
        for s,name in [(1,'low'),(-1,'high')]:
            res=linprog(F*s,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
            assert res.success and max(abs(A @ res.x - b))<1e-6 and min(res.x)>-1e-8
            row[name]=res.fun*s
        yield row
def bounds():
    for n in (40,80,120):
        for h in ['lognormal','gamma']:yield from transport(n,h)
def fracture():
    # Smallest number of upper-tail exclusions that can erase the gap under the variance bound.
    # This test is necessary only. The observed rank statistic cannot be recovered.
    a,b=[arms[k] for k in ('Japan_other','Japan_history')]
    for field,sd in [('u','su'),('t','st')]:
        w=getattr(a,field);h=getattr(b,field);s=getattr(a,sd)
        for k in range(1,23):
            low=w-s*sqrt((a.n-1)*k/(a.n*(a.n-k)))
            yield dict(measure=field,exclude_from_higher_group=k,retained_mean_at_least=low,
                       lower_group_mean=h,mean_gap_bound=low-h,
                       deleted_mean_needed=(a.n*w-(a.n-k)*h)/k)
if __name__=='__main__':
    put('jackknife',jackknife(dataset(sys.argv[1] if len(sys.argv)>1 else None)))
    put('fracture',fracture())
    put('gamma',shape())
    put('transport',bounds())
