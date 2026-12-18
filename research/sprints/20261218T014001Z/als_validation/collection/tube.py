"""P52f. Estimate source recoverability among healthy controls. No saved row outputs."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from nuisance import *
from itertools import product


def read(f):
    y,m,n,l,w=readmatrix(f)
    ix=(y.split!='External_Set_1')&(y.diagnosis=='Healthy_control')
    y=y[ix].copy()
    assert len(y)==214 and (y.tube=='HEPARIN').sum()==157
    y['case']=y.tube.eq('HEPARIN').astype(int)
    y['male']=y.sex.eq('Male').astype(int)
    assert (y.groupby('plate').case.nunique()==1).all()
    assert (y.groupby('plate').size()>0).all()
    p=m[m.assay.isin(PANEL)]
    assert len(p)==17 and p.assay.is_unique
    def dat(t):
        a=t.loc[y.index,p.index].copy()
        a.columns=p.assay
        return a[PANEL]
    return y,dat(n),dat(l)


def offsets(y,z,l):
    X=np.column_stack([np.ones(len(y)),y.case,y.male,(y.age-65)/10,y.split=='Testing'])
    p=np.linalg.pinv(X)
    h=np.diag(X @ p)
    ans=[]
    for tag,a in [('NPX',z),('LOD',l),('NPX_minus_LOD',z-l)]:
        b=p @ a.values
        r=a.values-X @ b
        se=np.sqrt(((p[1]/(1-h))**2) @ (r**2))
        sd=np.sqrt((r**2).sum(axis=0)/(len(y)-5))
        delete=b[1]-r*(p[1]/(1-h))[:,None]
        hp=a[y.case==1]
        ed=a[y.case==0]
        t=pd.DataFrame(dict(scale=tag,assay=PANEL,raw=hp.mean()-ed.mean(),adjusted=b[1],HC3=se,sd=sd,
                 leave_one_min=delete.min(axis=0),leave_one_max=delete.max(axis=0),
                 heparin_unique=hp.nunique(),edta_unique=ed.nunique()))
        ans.append(t)
    return pd.concat(ans,ignore_index=True)


def features(y,z,l):
    s=pd.read_csv(BASE.parent/'als_effects'/'results'/'contrasts.csv')
    shared=sorted(set(s.loc[s.SBMA40,'protein'])&set(PANEL))
    assert len(shared)==10
    yield 'age_sex',y[['age','male']]
    for name,a in [('NPX',z),('LOD',l),('NPX_minus_LOD',z-l)]:
        for k,proteins in [('17',PANEL),('16',[v for v in PANEL if v!='NEFL']),
                          ('shared',shared),('remaining6',[v for v in PANEL if v!='NEFL'and v not in shared])]:
            yield name+'_'+k,a[proteins]
        for v in PANEL:yield name+'_'+v,a[[v]]


def estimate(y,data,tr,te):
    # Train on healthy controls only, using tube as the binary target.
    assert (tr&te).sum()==0 and y.case[tr].nunique()==2
    t=y[te]
    i,j=(t.index[t.case==a]for a in [1,0])
    assert min(len(i),len(j))>0
    sex=np.equal.outer(t.loc[i,'male'].values,t.loc[j,'male'].values)
    age=np.abs(np.subtract.outer(t.loc[i,'age'].values,t.loc[j,'age'].values))
    sel={'all':np.ones_like(sex),'age_sex':sex&(age<=5)}
    res=[]
    for k,a in data:
        train=a[tr]
        if a.shape[1]==1:
            gap=train[y.case[tr]==1].mean().iloc[0]-train[y.case[tr]==0].mean().iloc[0]
            s=a.iloc[:,0]*np.sign(gap)
        else:
            v=(a-train.mean())/train.std().replace(0,1)
            model=LogisticRegression(C=1.,max_iter=800)
            model.fit(v[tr],y.case[tr])
            s=pd.Series(model.decision_function(v[te]),index=t.index)
        q=np.subtract.outer(s.loc[i].values,s.loc[j].values)
        wins=(q>0)+.5*(q==0)
        for tag,m in sel.items():
            if m.sum()==0:continue
            res.append(dict(feature=k,pairs=int(m.sum()),match=tag,
                            wins=wins[m].sum(),auc=wins[m].mean()))
    return pd.DataFrame(res)


def run(y,z,l,target):
    shift=offsets(y,z,l)
    shift.to_csv(target/'offsets.csv',index=False,float_format='%.9g')
    print(shift[shift.assay.isin(['NEFL','ART3','EDA2R'])].round(4).to_string(index=False))
    a=list(features(y,z,l))
    tr=y.split.eq('Training')
    parts=[]
    for h,e in product(y.loc[y.case==1,'plate'].unique(),y.loc[y.case==0,'plate'].unique()):
        te=y.plate.isin([h,e])
        parts.append(estimate(y,a,~te,te))
    v=estimate(y,a,tr,~tr)
    u=pd.concat(parts,ignore_index=True)
    k=['feature','match']
    w=u.groupby(k).agg(plate_pairs=('pairs','size'),wins=('wins','sum'),pairs=('pairs','sum'),
            mean_plate_auc=('auc','mean'),min_plate_auc=('auc','min'),max_plate_auc=('auc','max')).reset_index()
    w['auc']=w.wins/w.pairs
    assert w.loc[w.match=='all','pairs'].eq(157*57).all()
    v=v.merge(w,how='outer',on=k,suffixes=['_test','_plates'])
    v.to_csv(target/'recover.csv',index=False,float_format='%.9g')
    print(v[v.feature.str.match('.*_(17|16|shared|NEFL)$|age_sex')][
        ['feature','match','pairs_test','auc_test','plate_pairs','pairs_plates','auc_plates','mean_plate_auc']].round(4).to_string(index=False))


if __name__=='__main__':run(*read(sys.argv[1]),Path(sys.argv[2]))
