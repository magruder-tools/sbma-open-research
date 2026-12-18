"""L13f/g. Compare group contrasts in log units allowing correlated errors."""
from sources import *
from scipy.special import stdtridf


def holm(a):
    a=np.asarray(a)
    j=a.argsort()
    out=np.empty(len(a))
    out[j]=np.minimum(1,np.maximum.accumulate(a[j]*np.arange(len(a),0,-1)))
    return out


def marginal(est,se,df):
    m=se.shape[1]
    assert m>=2 and df.shape==se.shape
    # Two-sided union bound from marginal two-sided t intervals with alpha/m each.
    half=(se*stats.t.isf(.025/m,df)).sum(axis=1)
    lo,hi=np.zeros_like(est),np.ones_like(est)
    for _ in range(52):
        mid=(lo+hi)/2
        accept=abs(est)<=(se*stats.t.isf(mid[:,None]/(2*m),df)).sum(axis=1)
        lo,hi=np.where(accept,mid,lo),np.where(accept,hi,mid)
    assert ((abs(est)>half)==(hi<.05)).all()
    return half,hi


def one(d,site):
    delta,se,t,p=[d[site+k].to_numpy()for k in ['delta','se','t','p']]
    df=stdtridf(p/2,-abs(t))
    assert np.max(abs(stats.t.sf(abs(t),df)*2-p))<1e-10
    i=d.index.get_loc('INSL3')
    m=np.arange(len(d))!=i
    ee=delta[m]-delta[i]
    ss=np.column_stack([se[m],np.repeat(se[i],m.sum())])
    dd=np.column_stack([df[m],np.repeat(df[i],m.sum())])
    names=list(d.index[m])
    # The equal-weight contrast is an additional post hoc hypothesis.
    ids=[d.index.get_loc(x)for x in INDEX]
    w=np.array([.5,.5,-1.])
    h,mp=marginal(ee,ss,dd)
    h2,p2=marginal(np.array([w @ delta[ids]]),np.abs(w*se[ids])[None,:],df[ids][None,:])
    a=pd.DataFrame(dict(delta=ee,se1=ss[:,0],se2=ss[:,1],df1=dd[:,0],df2=dd[:,1],
            se_low=abs(ss[:,0]-ss[:,1]),se_high=ss.sum(axis=1),df_low=dd.min(axis=1),
            half=h,p_bound=mp),index=names)
    for rho in [-1,0,.5,.8]:
        sd=np.sqrt(ss[:,0]**2+ss[:,1]**2-2*rho*ss[:,0]*ss[:,1])
        a['p_r'+str(rho)]=2*stats.t.sf(abs(ee/sd),dd.min(axis=1))
    a['holm_bound']=holm(a.p_bound)
    a['holm_worst_t']=holm(a['p_r-1'])
    a['holm_fixed_2']=np.nan
    a.loc[INDEX[:2],'holm_fixed_2']=holm(a.loc[INDEX[:2],'p_bound'])
    z=abs(w*se[ids])
    a.loc['equal_weight_pair',['delta','half','p_bound','se_low','se_high','df_low']]=[
               w @ delta[ids],h2[0],p2[0],max(0.,2*z.max()-z.sum()),z.sum(),df[ids].min()]
    a['lo']=a.delta-a.half
    a['hi']=a.delta+a.half
    a['weak_t']=abs(a.delta/a.se_high)
    a['worst_t_p']=2*stats.t.sf(a.weak_t,a.df_low)
    # Conditional NIH adjustment assumes the same equal-variance two-sample
    # design for multiple outcomes on all 30 samples and the Table 1 age ranges.
    if site=='n':
        q=1.2*np.sqrt(7.5*28/(14*(7.75**2+7.25**2)))
        a['age_low']=a.delta-q*a.se_high
        a['age_high']=a.delta+q*a.se_high
        tstar=np.sqrt(np.maximum(0,a.weak_t**2-q**2)*27/(28+q**2))
        a['age_p_max']=2*stats.t.sf(tstar,27)
    print('site',site,'Holm marginal',sum(a.holm_bound<.05),'Holm tmax',sum(a.holm_worst_t<.05))
    return a


def contrasts(d,out):
    a,b=[one(d,k)for k in 'nu']
    # Require a common sign and success in both sites. No cross-site independence.
    p=np.where(a.delta*b.delta>0,np.maximum(a.p_bound,b.p_bound),1.)
    f=np.where(a.delta*b.delta>0,np.maximum(a.worst_t_p,b.worst_t_p),1.)
    common=pd.DataFrame(dict(both_bound=p,both_worst_t=f),index=a.index)
    common.loc[a.index[:-1],'holm_both_bound']=holm(p[:-1])
    common.loc[a.index[:-1],'holm_both_worst_t']=holm(f[:-1])
    print('min',np.min(p),np.min(f))
    print('two-site Holm',sum(common.holm_both_bound<.05),sum(common.holm_both_worst_t<.05))
    names=INDEX[:2]+['equal_weight_pair','ACRV1','TEX101','KLK3','ENPP5','ART3','MSTN']
    rows=[]
    for label,v in zip(['NIH','UCL'],[a,b]):
        sub=v.loc[names].join(common).copy()
        sub['site']=label
        rows.append(sub)
        keys=['delta','lo','hi','p_bound','holm_bound','holm_fixed_2','worst_t_p','p_r0','p_r0.8','holm_worst_t']
        if label=='NIH':keys+=['age_high','age_p_max']
        print(sub[keys].round(6).to_string())
    pd.concat(rows).rename_axis('name_minus_INSL3').to_csv(out/'bounds.csv',float_format='%.9g')


if __name__=='__main__':
    tab=assemble(*sys.argv[1:5])
    contrasts(tab,Path(sys.argv[5]))
