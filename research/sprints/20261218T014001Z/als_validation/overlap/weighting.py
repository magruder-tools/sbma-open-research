"""P55c. Freeze the scaling before checking arbitrary mixtures.
Summary output only. Run after scores.py.
"""
from scores import *
from orderbounds import frontier,limit


def fractional(df,out):
    d=frontier(15)
    # If a score uses any nonnegative weighted sum and has a fixed direction,
    # the ratio of the contrast to the bound on its SE is a weighted mean
    # of each individual ratio, with weights proportional to SE times weight.
    x=df[df.score.str.startswith("single_")].copy()
    assert (x.effect>0).all()
    u=x[x.study=='NIH']
    rows=[]
    for k in ['all']+list(u.score):
        a=u[u.score!=k]
        w=a.absolute_ratio.min()
        j,auc,lo=limit(d,15,w)
        b,c=a.effect.min(),a.effect.max()
        rows.append(dict(omit=k if k!='all'else 'none',min_t=w,min_d=w/np.sqrt(7.5),
                         max_bad_pairs=j,auc_floor=auc,cantelli=lo,min_effect=b,max_effect=c))
    f=pd.DataFrame(rows)
    print(f.round(4).to_string(index=False))
    f.to_csv(out/'mixtures.csv',index=False,float_format='%.9g')


def compare(y,v,shared,w,out):
    pred={}
    t=y.split.eq('Training')
    base=pd.concat([y[['age','male','hep']],v[['NEFL']]],axis=1)
    ext={'baseline':None,**{k:v[[k]]for k in shared},'average':(v @ w.ten_resid).to_frame('average'),
         'joint':v[shared]}
    for k,ex in ext.items():
        q=base if ex is None else pd.concat([base,ex],axis=1)
        a=(q-q[t].mean())/q[t].std()
        f=LogisticRegression(C=1.,tol=1.e-10,max_iter=1000)
        f.fit(a[t],y.loc[t,'case'])
        pred[k]=f.decision_function(a)
    pred=pd.DataFrame(pred,index=y.index)
    ev=y[~t]
    g=[('Testing',ev[ev.split=='Testing']),('Extra',ev[ev.split=='External_Set_1']),
            ('Pooled',ev),('Male',ev[ev.male==1]),
            ('Neurological',ev[(ev.hep==0)&ev.diagnosis.ne('Healthy_control')])]
    z=[]
    for name,r in g:
        u,cov=au(r,pred)
        u=u.reset_index(names='added').assign(subset=name)
        for field in ['auc','auc_tube','auc_sex_tube','auc_plate_sex']:
            u['delta_'+field]=u[field]-u[field].iloc[0]
        u['delta_se']=np.sqrt(np.maximum(0,np.diag(cov)+cov[0,0]-2*cov[:,0]))
        for lab,crit in [('plain',stats.norm.ppf(.975)),('twelve',stats.norm.ppf(1-.025/12))]:
            u[lab+'_lo']=u.delta_auc-u.delta_se*crit
            u[lab+'_hi']=u.delta_auc+u.delta_se*crit
        z.append(u)
    z=pd.concat(z)
    # The matched subset numbers are descriptive. Same nonlinear transformations
    # of component scores are never fitted using these evaluation outcomes.
    z.to_csv(out/'increment.csv',index=False,float_format='%.9g')
    for col in ['delta_auc','delta_auc_tube','plain_lo','twelve_lo']:
        print(col)
        print(z.pivot(index='added',columns='subset',values=col).round(4))


def robustness(als,df,out):
    q=df[df.score.str.startswith('single_')]
    bound=[]
    for study,u in q.groupby('study'):
        ne=df.loc[(df.study==study)&df.score.eq('NEFL'),'effect'].item()
        bound.append(dict(group=study,model='reported',minimum=u.effect.min(),maximum=u.effect.max(),
                NEFL=ne,min_gap=ne-u.effect.max(),max_gap=ne-u.effect.min(),min_separation=np.nan))
    for (g,m),x in als.groupby(['group','model']):
        a=x[x.score.str.startswith('single_')]
        ne=x.loc[x.score.eq('NEFL'),'effect'].item()
        assert len(a)==10
        bound.append(dict(group=g,model=m,minimum=a.effect.min(),maximum=a.effect.max(),
                    NEFL=ne,min_gap=ne-a.effect.max(),max_gap=ne-a.effect.min(),
                    min_separation=ne/a.effect.max()))
    b=pd.DataFrame(bound)
    b.to_csv(out/'envelope.csv',index=False,float_format='%.10g')
    print(b.iloc[:2])
    print(b.iloc[2:].min(numeric_only=True))
    print(b[b.model=='age_sex_tube'].min(numeric_only=True))
    print(als[als.score.isin(['balance_healthy','balance_raw','balance_resid','ten_resid'])]
          .groupby('score')[['effect','lo','min_deletion']].min())
    print(als[als.score.str.startswith('omit_')][['effect','lo','min_deletion']].min())


if __name__=='__main__':
    af,sf,target=sys.argv[1:]
    out=Path(target)
    y,v,shared,frames=get(af,sf)
    w,_,_=features(y,v,shared,frames)
    df=pd.read_csv(out/'sbma.csv')
    fractional(df,out)
    robustness(pd.read_csv(out/'als.csv'),df,out)
    compare(y,v,shared,w,out)
