"""R18c: exposure mixtures on reported times. No participant-level inferences."""
from delay import *
from scipy.optimize import minimize
from scipy.stats import norm,t as student


def matrix(d):
    a=savage(d)
    rows=read(d,'olinkdelay.xlsx')
    for time in TIMES:
        for pilot,k in [(FIRST,'A'),(SECOND,'B')]:
            tab={r[0]:(r[5],r[6])for r in rows[2:] if r[2]in [pilot,SAME] and r[4]==time}
            assert len(tab)==920
            a[k+'y'+str(time)]=a.name.map({j:h[0]for j,h in tab.items()})
            a[k+'s'+str(time)]=a.name.map({j:h[1]for j,h in tab.items()})
    return a


def bounds(v):
    summary=[]
    hit=[]
    y=v.diffd.abs().to_numpy()
    noise=(v.nse+v.use).to_numpy()
    # Include each time estimate once plus two SBMA contrasts, rounding source estimates outwards.
    count=len(v)*2+len(v)*len(TIMES)+v.one18.count()*len(TIMES)
    tail=.025/count
    for k,h in enumerate(TIMES,1):
        times=TIMES[:k]
        b=v[[p+'y'+str(t)for t in times for p in 'AB']].to_numpy()
        e=v[[p+'s'+str(t)for t in times for p in 'AB']].to_numpy()
        mean=v[['delay'+str(t)for t in times]].to_numpy()
        width=lambda a:np.maximum(0.0,a.max(axis=1))-np.minimum(0.0,a.min(axis=1))
        standard=2*width(mean)
        for lab,q in [('mean',0),('both',0),('nominal_normal',norm.isf(.025)),
                      ('family_normal',norm.isf(tail)),('family_t10',student.isf(tail,10))]:
            if lab=='mean':
                maximum=standard
            else:
                error=.00005+q*(e+.00005)
                maximum=2*(np.maximum(0.0,(b+error).max(axis=1))-np.minimum(0.0,(b-error).min(axis=1)))
            lower=np.maximum(y-q*noise,0)
            incompatible=lower>maximum
            for g,mask in [('all',np.ones(len(v),dtype=bool)),('nonhit',v.nonhit.to_numpy()),('AZ',v.AZ.to_numpy()),
                    ('not_AZ',~v.AZ.to_numpy()),('high_gap',y>=.5),('full',((v.U==1)&(v.N==1)).to_numpy())]:
                summary.append(dict(time=h,model=lab,q=q,group=g,parameters=count,n=mask.sum(),
                              median_abs_gap=np.median(y[mask]),median_max_time=np.median(maximum[mask]),
                              incompatible=sum(incompatible&mask),compatible=sum(mask&~incompatible)))
            if lab in ['mean','both','family_normal']:
                for i in np.where(v.sig)[0]:
                    hit.append(dict(name=v.name.iloc[i],time=h,model=lab,gap=v.diffd.iloc[i],
                                    min_abs=lower[i],max_time=maximum[i],outside=incompatible[i]))
    save('envelopes',summary)
    save('markers',hit)
    return pd.DataFrame(summary)


def predict(X,y,T,intercept):
    # A case contrast minus a second case contrast is twice a difference of two time mixtures.
    # Time 2 is the residual mass in each mixture. Center only to profile out an optional intercept.
    mx=X.mean(axis=0)if intercept else 0
    my=y.mean()if intercept else 0
    a=X-mx
    B=2*np.c_[a,-a]
    b=y-my
    n=X.shape[1]
    C=np.kron(np.eye(2),np.ones((1,n)))
    r=minimize(lambda w:np.mean((B @ w-b)**2),np.zeros(2*n),
               jac=lambda w:2*B.T @ (B @ w-b)/len(b),method='SLSQP',bounds=[(0,1)]*(2*n),
               constraints=[dict(type='ineq',fun=lambda w:1-C @ w,jac=lambda w:-C)],
               options={'maxiter':1500,'ftol':1e-12})
    assert r.success and np.max(C @ r.x)<1.000001
    beta=2*(r.x[:n]-r.x[n:])
    c=my-np.dot(mx,beta)if intercept else 0.0
    return T @ beta+c


def fit(v):
    rows=[]
    v=v.copy()
    v['family']=v.panel.str.replace('_II','',regex=False)
    family=v.family.to_numpy()
    for k,h in enumerate(TIMES,1):
        times=TIMES[:k]
        for transform in ['mean','A','B']:
            prefix={'mean':'delay','A':'Ay','B':'By'}[transform]
            X=v[[prefix+str(t) for t in times]].to_numpy()
            y=v.diffd.to_numpy()
            for add in [0,1]:
                for mode in ['in_sample','left_out']:
                    predictions=np.empty(len(v))
                    naive=np.empty(len(v))
                    if mode=='in_sample':splits=[(np.ones(len(v),bool),np.ones(len(v),bool))]
                    else:splits=[(family!=f,family==f)for f in np.unique(family)]
                    for train,test in splits:
                        predictions[test]=predict(X[train],y[train],X[test],add)
                        naive[test]=y[train].mean() if add else 0.0
                    for group,m in [('all',np.ones(len(v),bool)),('AZ',v.AZ.to_numpy()),
                                    ('not_AZ',~v.AZ.to_numpy()),('nonhit',v.nonhit.to_numpy())]:
                        e=y[m]-predictions[m]
                        u=y[m]-naive[m]
                        rows.append(dict(max_hour=h,curve=transform,intercept=add,estimation=mode,group=group,
                            n=m.sum(),rmse=np.sqrt(np.mean(e**2)),mae=np.mean(abs(e)),null_rmse=np.sqrt(np.mean(u**2)),
                            residual_median=np.median(e),improvement=1-np.dot(e,e)/np.dot(u,u)))
    save('common',rows)
    return pd.DataFrame(rows)


if __name__=='__main__':
    v=match(background(*sys.argv[1:3]),matrix(sys.argv[3]),'exact')
    r=bounds(v)
    print(r[(r.group=='all')&r.time.isin([4,18])][['time','model','q','n','incompatible','median_max_time']].round(3).to_string(index=False))
    g=fit(v)
    print(g[(g.max_hour.isin([4,18]))&(g.group=='all')&(g.curve=='mean')].round(3).to_string(index=False))
