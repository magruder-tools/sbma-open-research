"""P55d. Linear models fitted to a public ALS study. Summaries only."""
from scores import *
from orderbounds import frontier,limit


def tests(y,v,shared,frames,out):
    m=y.split.eq('Training')
    other=[k for k in PANEL if k not in shared+['NEFL']]
    choices=dict(NEFL=['NEFL'],ten=shared,joint=shared+['NEFL'],
        other=other+['NEFL'],seventeen=PANEL)
    for k in shared:
        choices['add_'+k]=[k,'NEFL']
        choices['skip_'+k]=[q for q in choices['joint']if q!=k]
    for k in PANEL:choices['drop_'+k]=[q for q in PANEL if q!=k]
    for k in shared:
        if all(f.loc[k,'AboveLOD']>=90 for f in frames):choices.setdefault('high',['NEFL']).append(k)
    cohorts={'all':m,'male':m&(y.male==1),'edta':m&(y.hep==0),'heparin':m&(y.hep==1)}
    ev=~m
    subsets={'testing':y.split.eq('Testing'),'extra':y.split.eq('External_Set_1'),
             'both':ev,'men':ev&(y.male==1),'neuro':ev&(y.hep==0)&y.diagnosis.ne('Healthy_control'),
             'edta':ev&(y.hep==0),'heparin':ev&(y.hep==1)}
    d=frontier(15)
    res=[]
    for group,train in cohorts.items():
        for reg in [.001,.01,.1,1.,10.,100.]:
            for label,prots in choices.items():
                if (reg!=1 or group!='all')and '_' in label:continue
                clin=[k for k in ['age','male','hep']if y[k][train].nunique()>1]
                x=pd.concat([y[clin],v[prots]],axis=1)
                mu,sd=x[train].mean(),x[train].std()
                z=(x-mu)/sd
                f=LogisticRegression(C=reg,tol=1e-10,max_iter=1000).fit(z[train],y.case[train])
                p=f.decision_function(z)
                h=pd.Series(f.coef_.ravel(),index=x.columns)/sd
                assert np.allclose(p,(x-mu) @ h+f.intercept_[0])
                r=dict(model=label,group=group,C=reg,terms=len(prots))
                for name,b in subsets.items():
                    r['auc_'+name]=stats.mannwhitneyu(p[b&(y.case==1)],p[b&(y.case==0)]).statistic/(
                            (b&(y.case==1)).sum()*(b&(y.case==0)).sum())
                for j,source in enumerate(frames):
                    frame=source.loc[prots]
                    k=frame.Study.iloc[0]
                    c=frame.Log2FoldChange*h[prots]
                    s=frame.se @ h[prots].abs()
                    e=c.sum()
                    r[k]=e
                    r[k+'_rescale']=e/c.abs().sum()
                    r[k+'_worst_se']=s
                    r[k+'_largest']=c.abs().idxmax()
                    r[k+'_wout_largest']=e-c[c.abs().idxmax()]
                    r[k+'_nefl']=c.get('NEFL',0)
                    r[k+'_shared']=c[c.index.isin(shared)].sum()
                    if j==0:
                        # Adding age as another predictor. Table 1, NIH all men.
                        # +/- 0.05 rounding per mean and SD. Assume same tube.
                        age_se=np.sqrt((7.85**2+7.35**2)/15)
                        da=h.age*(-1.1)
                        full=e+da
                        full_se=s+abs(h.age)*age_se
                        nearest=max(0,abs(full)-.1*abs(h.age))
                        r.update(se_ratio=abs(e)/s,floor=limit(d,15,abs(e)/s)[1],
                                 clinical=full,clinical_se=full_se,
                                 clinical_floor=limit(d,15,nearest/full_se)[1])
                res.append(r)
    df=pd.DataFrame(res)
    df.to_csv(out/'transfer.csv',index=False,float_format='%.10g')
    expected=pd.read_csv(out/'increment.csv')
    default=df[(df.group=='all')&(df.C==1)].set_index('model')
    for l,k in [('baseline','NEFL'),('joint','joint')]+[(k,'add_'+k)for k in shared]:
        for a,b in [('testing','Testing'),('extra','Extra'),('both','Pooled'),('men','Male'),('neuro','Neurological')]:
            ref=expected[(expected.subset==b)&(expected.added==l)].auc.item()
            assert abs(default.loc[k,'auc_'+a]-ref)<1.e-7
    cols=['NIH','UCL','NIH_rescale','UCL_rescale','se_ratio','floor','clinical','clinical_floor','auc_testing','auc_extra','auc_neuro']
    print(default.loc[~default.index.str.startswith(('drop_','skip_')),cols].round(3).to_string())
    for group in ['drop_','skip_']:
        sub=default[default.index.str.startswith(group)]
        print(group,sub[cols].agg(['min','max']).round(3).to_string())
    print(df[df.model.isin(['joint','seventeen'])].groupby(['model','group'])[
          ['NIH','UCL','NIH_rescale','UCL_rescale','floor']].min().round(3).to_string())
    print(default.loc[['joint','seventeen'],[k for k in default.columns if k.startswith(('NIH_','UCL_'))]].round(3).to_string())


if __name__=='__main__':
    af,sf,target=sys.argv[1:]
    y,v,shared,frames=get(af,sf)
    tests(y,v,shared,frames,Path(target))
