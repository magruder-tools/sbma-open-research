"""H04d–f. Age dependence, low values and paired-time literature comparator."""
from survey import *
sys.path.insert(0,str(root.parent))
from community import dataset

def paired():
    # Brambilla et al. RH at 1600 relative to 0800 in text at ages 30,70.
    # Published ratios are approximate. Linear age modulation on a log scale.
    for age in [30,35,40,50,57.3,60,70]:
        j=(age-30)/40
        a=.76**(1-j)*.89**j; b=1.18**(1-j)*.94**j
        yield dict(age=age,TT=a,LH=b,implied_product=a*b,
           if_endpoints_half_point_lower=.755**(1-j)*.885**j*1.175**(1-j)*.935**j,
           if_endpoints_half_point_higher=.765**(1-j)*.895**j*1.185**(1-j)*.945**j)
def explore(z,d):
    des=cluster_design(d)
    low=d.LH.lt(1)&d.LH.notna()
    vals={'under1':low,'under_limit':d.LH<.1,'low_LH_FSH':low&d.FSH.lt(1),
          'low_LH_high_T':low&d.TT.gt(29) if z=='L' else None}
    for cut in (0.,.1,.5,1.,2.):
        vals['floor_'+str(cut)]=np.log(d.LH.clip(lower=cut))
    for cut in (.1,.5,1.,2.):
        vals['trim_'+str(cut)]=np.log(d.LH.where(d.LH>=cut))
    for tag,eligible in [('all',d.M)]+([('no_rx',d.M&d.no_rx)] if z=='L' else []):
        for k,v in vals.items():
            if v is None:continue
            use=eligible&d.LH.notna()
            if k=='low_LH_FSH':use=use&d.FSH.notna()
            if k=='low_LH_high_T':use=use&d.TT.notna()
            is_log=k.startswith(('floor','trim'))
            pairs=[estimate(d,des,d.w,v.astype(float),use&mask,'age',targets)
                   for mask in [d.fast8,d.later]]
            A,B=pairs
            u=A[0]['mean'];w=B[0]['mean'];p=se(B[1]-A[1],des[1])
            df=min(A[0]['df'],B[0]['df']);sd=t.ppf(.975,df)*p
            # Avoid releasing sparse binary estimates. Denominators are survey groups.
            if not is_log and any(int(v[use&mask].sum())<10 for mask in [d.fast8,d.later]):
                yield dict(cycle=z,restriction=tag,measure=k,result='sparse')
                continue
            yield dict(cycle=z,restriction=tag,measure=k,result='geometric ratio' if is_log else 'prevalence difference',
                am=np.exp(u) if is_log else u,late=np.exp(w) if is_log else w,df=df,
                **dict(zip(['estimate','low','high'],(np.exp if is_log else np.array)([w-u,w-u-sd,w-u+sd]))))
def model(d,des,m,lab,adjust,alternative):
    use=m&(d.fast8|d.later)&d[lab].notna()
    if adjust:use&=d.bmi.notna()
    q=d.loc[use]
    age=(q.age.to_numpy()-35)/35
    late=q.later.to_numpy().astype(float)
    cols=[np.ones(len(q)),age,late,late*age]
    if adjust:cols+= [age**2,(q.bmi.to_numpy()-28)/5,((q.bmi.to_numpy()-28)/5)**2]
    X=np.asarray(cols).T
    v=np.log(q[lab].to_numpy());w=q.w.to_numpy()
    A=np.linalg.inv((X.T*w) @ X)
    beta=A @ (X.T @ (w*v))
    yhat=X @ beta
    ids=des[0][use.to_numpy()]
    G=des[1]
    K=sum(len(g) for g in G)
    df=sum(max(np.isin(g,ids).sum()-1,0) for g in G)
    z=t.ppf(.975,df)
    V=A @ (X.T*(w*(v-yhat)))
    for j,name in zip([0,1,(57.3-35)/35,None],['35','70','57.3','70_vs_35']):
        r=np.zeros(len(cols))
        r[2]=float(j is not None);r[3]=1 if j is None else j
        a=r @ beta
        qv=np.bincount(ids,weights=r @ V,minlength=K)
        assert abs(qv.sum())<1e-7
        s=se(qv,G)
        yield dict(n=len(w),df=df,age=name,adjust=adjust,restriction=alternative,analyte=lab,
             ratio=np.exp(a),low=np.exp(a-z*s),high=np.exp(a+z*s),log_se=s,p=2*t.sf(abs(a)/s,df))
def main(folder):
    a=[];b=[]
    for z in ('L','P'):
        d=load(z,folder)
        if z=='L':
            ref=dataset(folder)
            assert np.allclose(ref.LH,d.LH,equal_nan=True) and np.array_equal(ref.M,d.M&d.ASI.notna())
            d['no_rx']=ref.RXQ033.eq(2)
        a+=list(explore(z,d))
        des=cluster_design(d)
        for tag,mask in [('all',d.M),('LH_ge_1',d.M&d.LH.ge(1))]+([('no_rx',d.M&d.no_rx)] if z=='L' else []):
            for adjust in (False,True):
                for lab in ['LH','FSH','SHBG']+(['TT','ASI'] if z=='L' else []):
                    b.extend(dict(cycle=z,**r)for r in model(d,des,mask,lab,adjust,tag))
    for k,rows in [('floors',a),('age',b),('paired',list(paired()))]:
        pd.DataFrame(rows).to_csv(root/(k+'.csv'),index=False,float_format='%.9g')
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else None)
