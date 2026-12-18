"""P55. Cross-disease group contrasts and conditional ordering floors.
The code never predicts a diagnosis for an SBMA participant.
"""
from pathlib import Path
import sys,hashlib
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from nuisance import *
from orderbounds import frontier,limit
AGE=1.2*np.sqrt(7.5*28/(14*(7.75**2+7.25**2)))


def get(als,sbma):
    assert hashlib.sha256(Path(sbma).read_bytes()).hexdigest()=='d79e58a2ffc8ff023d63e66ed729ce14a53f61b1be2b957f7f29100878ac7703'
    y,v,s,shared=tables(als)
    x=pd.read_excel(sbma,sheet_name='Fig2 B.D+Fig3',header=1)
    x['row']=x.index+3
    x=x[x.Protein.isin(PANEL)]
    frames=[x[x.Study==k].set_index('Protein').loc[PANEL]for k in ['NIH','UCL']]
    assert all(len(f)==17 for f in frames)
    r=pd.read_csv(BASE.parent/'als_effects'/'results'/'focal_inputs.csv')
    for f in frames:
        z=r[r.cohort==f.Study.iloc[0]].set_index('protein')
        assert np.allclose(f.loc[shared+['NEFL'],'Log2FoldChange'],z.loc[shared+['NEFL'],'beta'])
    assert np.allclose(2*stats.t.sf(frames[0].t.abs().values,28),frames[0].P.values,rtol=1.e-8,atol=1.e-13)
    return y,v[PANEL],shared,frames


def fit_control(y,v,use):
    h=(y.split=='Training')&(y.case==0)
    if use=='healthy':h&=(y.diagnosis=='Healthy_control')
    x=np.column_stack((np.ones(len(y)),(y.age-65)/10,y.male,y.hep))
    b=np.linalg.lstsq(x[h],v.values[h],rcond=None)[0]
    adj=pd.DataFrame(v.values-x @ b,index=v.index,columns=v.columns)
    sd=np.sqrt((adj[h]**2).sum()/(h.sum()-x.shape[1]))
    return adj,sd


def features(y,v,shared,frames):
    # Direction from the published Chia differential analysis, including only
    # uniquely named assay targets. Six remaining directions from the same
    # training subset using the three covariates, for a comparison only.
    s=pd.read_csv(BASE.parent/'als_effects'/'results'/'contrasts.csv').set_index('protein')
    train=y.split.eq('Training')
    w=y.loc[train]
    x=np.column_stack([np.ones(len(w)),(w.age-65)/10,w.male,w.hep,w.case])
    est=pd.Series(np.linalg.lstsq(x,v.values[train],rcond=None)[0][-1],index=v.columns)
    common=shared+['NEFL']
    sign=np.sign(est)
    sign.loc[common]=np.sign(s.loc[common,'ALSd'])
    assert (sign.loc[common]==np.sign(est.loc[common])).all() and sign.NEFL==1
    z0,sd=fit_control(y,v,'all')
    _,hs=fit_control(y,v,'healthy')
    other=[k for k in PANEL if k not in common]
    tab=pd.DataFrame(dict(shared=sign.index.isin(shared),direction=sign,sd=sd,sd_healthy=hs,
            NIH_row=frames[0].row,UCL_row=frames[1].row))
    wts={}
    def mk(names,d=sd):
        a=sign/d
        return a.where(a.index.isin(names),0.)/len(names)
    for k,d in [('resid',sd),('healthy',hs),('raw',1.)]:
        m=mk(shared,d)
        n=mk(['NEFL'],d)
        wts['ten_'+k]=m
        wts['balance_'+k]=n-m
    wts['NEFL']=mk(['NEFL'])
    wts['remaining6']=mk(other)
    wts['panel17']=mk(PANEL)
    for k in shared:
        wts['omit_'+k]=mk([j for j in shared if j!=k])
    for k in shared:
        wts['single_'+k]=mk([k])
    good=[k for k in shared if min(f.loc[k,'AboveLOD']for f in frames)>=90]
    if good:wts['detection90']=mk(good)
    return pd.DataFrame(wts),tab,z0


def sbma(w,frames,out):
    d=frontier(15)
    rows=[]
    for j,f in enumerate(frames):
        for k,h in w.items():
            effect=h @ f.Log2FoldChange
            scale=h.abs() @ f.se
            ratio=abs(effect)/scale
            q={'study':f.Study.iloc[0],'score':k,'components':int((h!=0).sum()),
                  'effect':effect,'sum_marginal_se':scale,'absolute_ratio':ratio}
            if j==0:
                i,auc,cant=limit(d,15,ratio)
                q.update(age_half_width=AGE*scale,worst_d=ratio/np.sqrt(7.5),
                        max_bad_pairs=i,auc_floor=auc,cantelli=cant)
            rows.append(q)
    s=pd.DataFrame(rows)
    print(s[~s.score.str.contains('omit|single')].round(4).to_string(index=False))
    s.to_csv(out/'sbma.csv',index=False,float_format='%.10g')
    print('Without one marker')
    print(s[(s.score.str.startswith('omit'))&(s.study=='NIH')][['worst_d','auc_floor']].agg(['min','max']))


def contrasts(a,r):
    z=a.case.values
    for label,features in [('crude',[]),('age_sex_tube',[(a.age-65)/10,a.male,a.hep]),
                              ('age_sex_plate',[(a.age-65)/10,a.male]+[c for _,c in pd.get_dummies(a.plate,drop_first=True).items()])]:
        x=np.column_stack([np.ones(len(a)),z]+[f for f in features if f.nunique()>1])
        if np.linalg.matrix_rank(x)<x.shape[1]:continue
        p=np.linalg.pinv(x)
        lev=np.diag(x @ p)
        if lev.max()>=.9999:continue
        val=r.loc[a.index].values
        beta=p @ val
        resid=val-x @ beta
        se=np.sqrt(((p[1]/(1-lev))**2) @ resid**2)
        dl=beta[1]-resid*(p[1]/(1-lev))[:,None]
        q=stats.t.ppf(.975,len(x)-x.shape[1])
        yield pd.DataFrame(dict(score=r.columns,model=label,cases=sum(z),controls=len(z)-sum(z),
             effect=beta[1],HC3=se,lo=beta[1]-q*se,hi=beta[1]+q*se,
             min_deletion=dl.min(axis=0),max_deletion=dl.max(axis=0),max_leverage=lev.max()))


def evaluate(y,v,z0,w,out):
    # All AUCs use prespecified orientations. Compare residual and raw scores.
    raw=v @ w
    resid=z0 @ w
    ev=y[y.split!='Training']
    t=[('Testing',ev[ev.split=='Testing']),('Extra',ev[ev.split=='External_Set_1']),
              ('Both',ev),('Male',ev[ev.male==1]),('Female',ev[ev.male==0]),
              ('Neurological',ev[(ev.hep==0)&ev.diagnosis.ne('Healthy_control')]),
              ('Healthy',ev[ev.diagnosis!='Neurological_control']),('Heparin',ev[ev.hep==1]),
              ('EDTA',ev[ev.hep==0])]
    estimates=[]
    ranks=[]
    k=['NEFL','ten_resid','balance_resid','remaining6','panel17','detection90']
    for key,a in t:
        for c in contrasts(a,raw):
            estimates.append(c.assign(group=key))
        for name,r in [('raw',raw),('residualized',resid)]:
            u,cov=au(a,r[k])
            u=u.reset_index(names='score').assign(group=key,inputs=name)
            u['delta_NEFL']=u.auc-u.auc.iloc[0]
            u['delta_se']=np.sqrt(np.maximum(0,np.diag(cov)+cov[0,0]-2*cov[:,0]))
            ranks.append(u)
    t=pd.concat(estimates)
    print(t[(t.score.isin(k[:5]))&(t.model=='age_sex_tube')&t.group.isin(['Testing','Extra','Neurological','Both'])]
          [['group','score','effect','lo','hi','min_deletion','max_deletion']].round(3).to_string(index=False))
    t.to_csv(out/'als.csv',index=False,float_format='%.8g')
    r=pd.concat(ranks)
    print(r[(r.group.isin(['Testing','Extra','Neurological','Both']))&(r.inputs=='residualized')]
           [['group','score','auc','auc_tube','delta_NEFL','delta_se']].round(4).to_string(index=False))
    r.to_csv(out/'ranking.csv',index=False,float_format='%.8g')


if __name__=='__main__':
    af,sf,target=sys.argv[1:]
    out=Path(target)
    y,v,shared,frames=get(af,sf)
    w,details,z0=features(y,v,shared,frames)
    details.to_csv(out/'weights.csv',index_label='target',float_format='%.10g')
    sbma(w,frames,out)
    evaluate(y,v,z0,w,out)
