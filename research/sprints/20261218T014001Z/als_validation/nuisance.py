"""P52. Aggregate transport checks. No predictions, participant records or fitted model saved."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
BASE=Path(__file__).resolve().parent
sys.path.insert(0,str(BASE.parent/'locus'/'tract'/'als'))
from bridge import readmatrix
PANEL='ACTN2 ART3 CA3 CSRP3 DUSP29 EDA2R FGF21 GZMH HS6ST2 HSPB6 KLK4 LIF MEGF10 MYOM3 NEB NEFL SSC4D'.split()


def tables(f):
    y,a,z,lod,warn=readmatrix(f)
    s=pd.read_csv(BASE.parent/'als_effects'/'results'/'contrasts.csv')
    s=s[s.SBMA40].set_index('protein')
    shared=[k for k in PANEL if k in s.index]
    assert len(shared)==10 and len(s)==40
    keep=set(s.index)|set(PANEL)
    g=a[a.assay.isin(keep)]
    assert len(g)==len(keep) and g.assay.is_unique
    v=z[g.index].copy()
    v.columns=g.assay
    v=v[sorted(keep)]
    y['hep']=(y.tube=='HEPARIN').astype(int)
    y['male']=(y.sex=='Male').astype(int)
    y['fraction']=((y.age-y.age.round()).abs()>1e-7).astype(int)
    return y,v,s,shared


def features(y,v,s,shared):
    m=y.split.eq('Training')
    uk=y.loc[m]
    other=[p for p in PANEL if p not in shared+['NEFL']]
    clinical=y[['age','male','hep']].copy()
    technical=pd.concat([y[['ix','hep']],pd.get_dummies(y.plate,dtype=int)],axis=1)
    control=y[m&(y.case==0)]
    scaled=v.copy()
    for tube in ['HEPARIN','EDTA']:
        ref=v.loc[control.index[control.tube==tube]]
        scaled.loc[y.tube==tube]=(v.loc[y.tube==tube]-ref.mean())/ref.std()
    combined=lambda keys:pd.concat([clinical,v[keys]],axis=1)
    return {'sex_age':clinical[['age','male']], 'clinical':clinical,'clinical_fraction':y[['age','male','hep','fraction']],
          'technical':technical,'technical_fraction':pd.concat([technical,y[['fraction']]],axis=1),
          'common10':v[shared],'common10_std':scaled[shared],'remaining6':v[other],
          'panel17':v[PANEL],'panel17_std':scaled[PANEL],
          'panel16_clinical':combined([k for k in PANEL if k!='NEFL']),
          'panel17_clinical':combined(PANEL),'sbma40':v[list(s.index)]}


def score(y,v,s,shared):
    t=y.split.eq('Training')
    preds={}
    fixed={'tube':y.hep,'age_fraction':y.fraction,'NEFL':v.NEFL}
    # Estimate category rates in training with simple add-one smoothing
    for name,keys in [('tube_precision',['hep','fraction']),('tube_sex_precision',['hep','male','fraction']),
                       ('plate_precision',['plate','fraction'])]:
        r=y[t].groupby(keys).case.agg(['sum','size'])
        p=((r['sum']+1)/(r['size']+2)).rename('score')
        fixed[name]=y.join(p,on=keys).score.fillna(y.loc[t,'case'].mean())
    for k,w in fixed.items():preds['fixed',k]=np.array(w)
    for k,x in features(y,v,s,shared).items():
        u=(x-x[t].mean())/x[t].std()
        assert np.isfinite(u).all().all()
        for idx,alg in [('logit',LogisticRegression(C=1.,max_iter=800)),
                ('rf',RandomForestClassifier(n_estimators=500,max_features=min(x.shape[1],11)if x.shape[1]>10 else 'sqrt',
                                           random_state=22517,n_jobs=1,min_samples_leaf=1))]:
            alg.fit(u[t],y.case[t])
            preds[idx,k]=alg.predict_proba(u)[:,1]
    return pd.DataFrame(preds,index=y.index)


def au(y,r):
    pos=y.index[y.case.eq(1)]
    neg=y.index[y.case.eq(0)]
    a,b=r.loc[pos].values,r.loc[neg].values
    mat=(a[:,None,:]>b[None,:,:])+0.5*(a[:,None,:]==b[None,:,:])
    out=pd.DataFrame(index=r.columns)
    out['auc']=mat.mean(axis=(0,1))
    assert np.allclose(out.auc,stats.mannwhitneyu(a,b,axis=0).statistic/(len(pos)*len(neg)))
    # Observation-level first-order placements as in DeLong. Conditional on training.
    cov=np.cov(mat.mean(axis=1),rowvar=False,ddof=1)/len(pos)+np.cov(mat.mean(axis=0),rowvar=False,ddof=1)/len(neg)
    cov=np.atleast_2d(cov)
    out['se']=np.sqrt(np.diag(cov))
    allowed=np.ones((len(pos),len(neg)),bool)
    for key,field in [('tube','tube'),('sex_tube','sex'),('plate_sex','plate')]:
        allowed&=(y.loc[pos,field].values[:,None]==y.loc[neg,field].values[None,:])
        out['pairs_'+key]=int(allowed.sum())
        out['auc_'+key]=mat[allowed].mean(axis=0) if np.any(allowed)else np.nan
    out['cases']=len(pos)
    out['controls']=len(neg)
    return out,cov


def trials(y,r,out):
    rows=[]
    deltas=[]
    for split,idx in [('Testing',y.split.eq('Testing')),('External_Set_1',y.split.eq('External_Set_1'))]:
        a=y[idx]
        for name,v in [('All',a),('Healthy',a[a.diagnosis!='Neurological_control']),
                  ('Shared_EDTA_neuro',a[(a.diagnosis!='Healthy_control')&(a.hep==0)]),
                  ('Heparin',a[a.hep==1]),('EDTA',a[a.hep==0]),
                  ('Male',a[a.sex=='Male']),('Female',a[a.sex=='Female'])]:
            if min(v.case.sum(),len(v)-v.case.sum())<10:continue
            tbl,cov=au(v,r)
            tbl['split'],tbl['group']=split,name
            rows.append(tbl)
            def diff(k1,k2):
                i,j=[r.columns.get_loc(k) for k in (k1,k2)]
                sd=np.sqrt(max(0.,cov[i,i]+cov[j,j]-2*cov[i,j]))
                d=(tbl.auc.iat[i]-tbl.auc.iat[j])
                return {'split':split,'group':name,'a':'_'.join(k1),'b':'_'.join(k2),
                      'diff':d,'se':sd,'lo':d-1.96*sd,'hi':d+1.96*sd}
            for alg in ['rf','logit']:
                m=alg,'panel17_clinical'
                for z in [('fixed','NEFL'),(alg,'panel17'),(alg,'clinical'),(alg,'panel16_clinical'),(alg,'common10')]:
                    deltas.append(diff(m,z))
    b=pd.concat(rows).rename_axis(['method','inputs']).reset_index()
    print(b[(b.split=='Testing')&b.group.eq('All')][['method','inputs','auc','se','auc_tube','auc_sex_tube','auc_plate_sex']].round(3).to_string(index=False))
    b.to_csv(out/'performance.csv',index=False,float_format='%.8g')
    pd.DataFrame(deltas).to_csv(out/'differences.csv',index=False,float_format='%.8g')
    # Age precision across the two splits. Avoid reporting small subgroups.
    s=[]
    for split,m in [('Primary',y.split.ne('External_Set_1')),('Training',y.split.eq('Training')),
                       ('Testing',y.split.eq('Testing')),('External_Set_1',y.split.eq('External_Set_1'))]:
        for tube in ['All','EDTA','HEPARIN']:
            t=y[m]if tube=='All'else y[m&y.tube.eq(tube)]
            for g,v in [('ALS',t[t.case==1]),('Control',t[t.case==0]),
                        ('Healthy',t[t.diagnosis=='Healthy_control']),('Neurological',t[t.diagnosis=='Neurological_control'])]:
                if len(v)<10:continue
                s.append(dict(split=split,tube=tube,group=g,n=len(v),male=v.male.sum(),frac_age=v.fraction.sum(),age=v.age.mean()))
    s=pd.DataFrame(s)
    s.to_csv(out/'counts.csv',index=False,float_format='%.6g')
    print(s[s.split=='Primary'].round(2).to_string(index=False))


if __name__=='__main__':
    f,out=sys.argv[1:]
    y,v,s,shared=tables(f)
    trials(y,score(y,v,s,shared),Path(out))
