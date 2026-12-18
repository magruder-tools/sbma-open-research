"""P52d. Matched baselines for assessing what adding the other 16 proteins buys."""
from conditional import *


def exact(y,v,s,shared):
    train=y.split.eq('Training')
    test=y.split.eq('Testing')
    ctrl=train&(y.case==0)
    n=v.NEFL
    c=y[['age','male','hep']].copy()
    dic={('simple','raw'):n}
    for mode in ['center','std']:
        a=n.copy()
        for tube in y.tube.unique():
            mask=y.tube.eq(tube)
            t=n[mask&ctrl]
            a.loc[mask]=(n[mask]-t.mean())/(t.std()if mode=='std'else 1.)
        dic['simple',mode]=a
    dr={}
    for tag,k in [('nefl',['NEFL']),('all',PANEL),('shared',['NEFL']+shared)]:
        m=pd.concat([c,v[k]],axis=1)
        m=(m-m[train].mean())/m[train].std()
        alg=LogisticRegression(C=1.,max_iter=800)
        alg.fit(m[train],y.case[train])
        dic['logit',tag]=alg.predict_proba(m)[:,1]
        if tag=='shared':continue
        for a,nt in [('rf',11),('rf_fraction',11/20)]:
            reps=[]
            for j in range(10 if a=='rf'else 1):
                w=min(len(m.columns),nt) if a=='rf'else nt
                f=RandomForestClassifier(n_estimators=500,max_features=w,min_samples_leaf=1,random_state=22517+j,n_jobs=1)
                f.fit(m[train],y.case[train])
                r=f.predict_proba(m)[:,1]
                if j==0:dic[a,tag]=r
                reps.append(r)
            if a=='rf':dr[tag]=reps
    return pd.DataFrame(dic,index=y.index),dr


def gaps(y,v,out):
    m=[]
    for (split,t) in [('Training',y.split.eq('Training')),('Testing',y.split.eq('Testing')),
                  ('Extra',y.split.eq('External_Set_1')),('Evaluation',y.split.ne('Training'))]:
        for k,s in [('Cases',y.case==1),('Healthy',y.diagnosis=='Healthy_control'),('Control',y.case==0)]:
            for tube in ['EDTA','HEPARIN']:
                w=y[t&s&(y.tube==tube)]
                if len(w)<10:continue
                n=v.loc[w.index].NEFL
                m.append(dict(split=split,group=k,tube=tube,n=len(w),mean=n.mean(),sd=n.std(),median=n.median(),
                              age=w.age.mean(),males=w.male.sum()))
    m=pd.DataFrame(m)
    print(m[m.split.isin(['Training','Evaluation'])].round(3).to_string(index=False))
    m.to_csv(out/'nefl.csv',index=False,float_format='%.8g')


def run(y,p,reps,out):
    tbl=[]
    u=y[y.split!='Training']
    tests=[('Testing',u[u.split=='Testing']),('Extra',u[u.split=='External_Set_1']),('Evaluation',u),
           ('EDTA',u[u.tube=='EDTA']),('Neurological',u[(u.tube=='EDTA')&(u.diagnosis=='Neurological_control')|
                    ((u.tube=='EDTA')&(u.case==1))]),('Heparin',u[u.tube=='HEPARIN'])]
    for j,(name,t)in enumerate(tests):
        for k,(base,other)in enumerate([
          (('simple','raw'),[('simple','center'),('simple','std'),('logit','nefl'),('rf','nefl')]),
          (('simple','std'),[('rf','all'),('logit','all')]),
          (('rf','nefl'),[('rf','all')]),(('rf_fraction','nefl'),[('rf_fraction','all')]),
          (('logit','nefl'),[('logit','all'),('logit','shared')])]):
            a=pd.DataFrame(boot(t,p,name,5150+j,selected=[base]+other))
            a=a[a.model!='_'.join(base)].copy()
            a['base']='_'.join(base)
            tbl.append(a.rename(columns={'nefl':'base_auc'}))
    r=pd.concat(tbl)
    r.to_csv(out/'fair.csv',index=False,float_format='%.8g')
    print(r[((r['set']=='Testing')&(r['match']=='pooled'))|
            (r.base.isin(['rf_nefl','logit_nefl'])&(r['match']=='tube')&(r.model.str.endswith('all')))]
        [['set','match','model','base','auc','base_auc','diff','pctlo','pcthi']].round(4).to_string(index=False))
    st=[]
    for j in range(len(reps['nefl'])):
        z=pd.DataFrame({k:v[j]for k,v in reps.items()},index=y.index)
        for name,t in tests:
            a=au(t,z)[0]
            for tag in ['auc','auc_tube','auc_sex_tube','auc_plate_sex']:
                row=a[tag]
                st.append(dict(seed=22517+j,group=name,comparison=tag,nefl=row.nefl,full=row['all'],diff=row['all']-row.nefl))
    rr=pd.DataFrame(st)
    rr.to_csv(out/'seeds.csv',index=False,float_format='%.8g')
    print(rr[rr.group=='Testing'].groupby('comparison')['diff'].agg(['min','median','max']).round(4))


if __name__=='__main__':
    f,out=sys.argv[1:]
    y,v,s,shared=tables(f)
    gaps(y,v,Path(out))
    run(y,*exact(y,v,s,shared),Path(out))
