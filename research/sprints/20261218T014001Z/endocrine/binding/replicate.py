"""H03e. Independent periods and a different four-moment calibration implementation."""
from profiles import *
from sources import read_part
from scipy.optimize import least_squares
from scipy.special import softmax
from scipy.stats import chi2

def panel(z,folder=None):
    d=cycle(z,folder,keep_index=True)
    labs=read_part(z,'TST',folder)
    names=['LBXSHBG']+(['LBXLUH'] if z in 'PL' else [])
    if z in 'HI':
        assert list(labs[['LBXTST','LBXSHBG']].count())=={'H':[7559,6578],'I':[7207,6959]}[z]
    if z=='L':names.append('LBDTSTSI')
    d=d.join(labs[names],validate='1:1').reset_index(drop=True)
    if z!='P':
        d['Tnm']=d.LBXTST*.0347 if z!='L' else d.LBDTSTSI
        d['T_high']=d.Tnm.gt(7.40*3.47)
        d['fixed']=free(d.Tnm,d.LBXSHBG)
    if z in 'PL':d['LH']=d.LBXLUH
    d['S']=d.LBXSHBG
    d['S_high']=d.S.gt(76.7)
    d['male']=d.RIAGENDR.eq(1)&d.age.between(27,78)&d.w.gt(0)
    if z=='L':
        # Independently reproduce the main comparison including albumin completeness.
        a=data(folder)
        d['male']&=a.albumin.notna()
        assert np.allclose(a.S,d.S,equal_nan=True)
    return d
def matrix(q,age=55.7,sa=11.9,mu=60.28,sd=21.1,mode='age_S'):
    A=(q.age.to_numpy()-age)/12
    X=[A,A*A-(sa/12)**2]
    if mode!='age':
        b=(q.S.to_numpy()-mu)/20
        X.append(b)
        if mode=='age_S':X.append(b*b-(sd/20)**2)
    return np.array(X)
def solve(M,lw):
    def f(b):return M @ softmax(lw+b @ M)
    def J(b):
        p=softmax(lw+b @ M)
        return (M*p) @ M.T-np.outer(M @ p,M @ p)
    res=least_squares(f,np.zeros(M.shape[0]),jac=J,method='trf',
                      max_nfev=350,gtol=1e-11,xtol=1e-12,ftol=1e-12)
    if abs(res.fun).max()>1e-6:raise ArithmeticError('missed moments')
    p=softmax(lw+res.x @ M)
    return p
def survey(z,d):
    ids,G=cluster_design(d)
    keys=['S','S_high']+(['Tnm','T_high','fixed'] if z!='P' else [])+(['LH'] if z in 'PL' else [])
    for tag,mask in [('all',d.male),('fast8',d.male&d.fast.ge(8)&d.PHDSESN.eq(0))]:
        use=mask&d[keys].notna().all(axis=1)
        q=d[use];K=ids[use.to_numpy()]
        assert q.S.notna().all()
        lw=np.log(q.w.to_numpy())
        V=q[keys].to_numpy().astype(float)
        df=sum(max(np.isin(g,K).sum()-1,0) for g in G)
        zcrit=t.ppf(.975,df)
        for mode in ['age','age_S']:
            X=matrix(q,mode=mode)
            p=solve(X,lw)
            if z=='L' and tag=='all':
                prior=pd.read_csv(root/'profiles.csv')
                for name,value in zip(keys,V.T @ p):
                    k={'T_high':'highT','S_high':'s_high'}.get(name,name)
                    v=prior.loc[(prior.group=='all')&(prior.model==mode)&(prior.measure==k),'mean'].item()
                    assert abs(value-v)<1e-5
            m=V.T @ p
            reps=[];f=[]
            for group in G:
                j=len(group)
                u=lw.copy()
                u[np.isin(K,group)]+=np.log(j/(j-1))
                for k in group:
                    keep=K!=k
                    tweight=solve(X[:,keep],u[keep])
                    reps.append(V[keep].T @ tweight);f.append((j-1)/j)
            reps=np.asarray(reps)
            if mode=='age':
                age_mean=m;age_reps=reps
                continue
            effect=m-age_mean
            rchange=(reps-age_reps)-effect
            se1=np.sqrt(np.array(f) @ (reps-m)**2)
            se2=np.sqrt(np.array(f) @ rchange**2)
            for i,key in enumerate(keys):
                yield dict(period=z,group=tag,measure=key,n=len(q),weight_eff=1/(p @ p),
                    max_weight=max(p),df=df,age_only=age_mean[i],age_S=m[i],se=se1[i],
                    change=effect[i],lo=effect[i]-zcrit*se2[i],hi=effect[i]+zcrit*se2[i],
                    ratio=m[i]/age_mean[i],max_deletion_shift=max(abs(rchange[:,i])))
def sensitivity(d):
    use=d.male&d.LH.notna()&d.Tnm.notna()&d.S.notna()
    q=d[use]
    v=q[['Tnm','LH','fixed','T_high']].to_numpy().astype(float)
    lw=np.log(q.w.to_numpy())
    dx=21.1*t.ppf(.975,28)/np.sqrt(29)
    da=11.9*t.ppf(.975,29)/np.sqrt(30)
    for a in [55.7-da,55.7,55.7+da]:
        for u in [60.28-dx,60.28,60.28+dx]:
            for s in [21.1*np.sqrt(28/chi2.ppf(.975,28)),21.1,21.1*np.sqrt(28/chi2.ppf(.025,28))]:
                M=matrix(q,age=a,mu=u,sd=s)
                p=solve(M,lw)
                x,y,f,h=v.T @ p
                yield dict(age_mean=a,S_mean=u,S_sd=s,n_eff=1/(p @ p),max_weight=max(p),
                    Tnm=x,LH=y,FT_fixed=f,high_T=h,flag='weak' if max(p)>.05 or 1/(p @ p)<100 else 'pass')
if __name__=='__main__':
    folder=sys.argv[1] if len(sys.argv)>1 else None
    frames=[]
    for z in ('H','I','P','L'):
        q=panel(z,folder)
        frames.extend(survey(z,q))
    pd.DataFrame(frames).to_csv(root/'replication.csv',index=False,float_format='%.9g')
    pd.DataFrame(sensitivity(q)).to_csv(root/'targets.csv',index=False,float_format='%.9g')
