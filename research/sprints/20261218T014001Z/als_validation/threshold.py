"""P52e. Average sensitivity over high-specificity ROC regions and OOF operating points.
Only aggregate outputs. All comparisons descriptive and exposed to feature selection.
"""
from nuisance import *
from sklearn.metrics import roc_curve, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def estimates(s,g,u,v,alpha):
    # Each case enters the ROC between fractions h and h+z of controls
    # with higher and higher-or-equal scores. Integrate the linear tie ramp.
    w=s[g==1][:,None]-s[g==0][None,:]
    h=(v @ (w<0).T)/v.shape[1]
    z=(v @ (w==0).T)/v.shape[1]
    span=np.maximum(0.,alpha-h)
    rise=np.minimum(span,z)
    total=span-rise+np.divide(.5*rise**2,z,out=np.zeros_like(z),where=z>0)
    r=(u*total).mean(axis=1)/alpha
    x,y,_=roc_curve(g,s,drop_intermediate=False)
    i=x<=alpha
    assert np.isclose(r[0],np.trapezoid(np.r_[y[i],np.interp(alpha,x,y)],np.r_[x[i],alpha])/alpha)
    if alpha==1:assert np.isclose(r[0],roc_auc_score(g,s))
    return r


def run(y,v,out):
    c=y[['age','male','hep']].copy()
    t=y.split.eq('Training').to_numpy()
    g=y.case.to_numpy()
    a=np.arange(t.sum())
    splits=list(StratifiedKFold(5,shuffle=True,random_state=22517).split(a,g[t]))
    cases=[('Testing',y.split.eq('Testing')),('Extra',y.split.eq('External_Set_1')),
         ('Evaluation',y.split.ne('Training')),('Neuro',~t&y.hep.eq(0)&y.diagnosis.ne('Healthy_control'))]
    def algo(tag):
        f=RandomForestClassifier(n_estimators=500,max_features=(11 if m.shape[1]>10 else 4),
            random_state=22517,n_jobs=1) if tag=='rf' else LogisticRegression(C=1.,max_iter=800)
        return make_pipeline(StandardScaler(),f)
    rows=[]
    op=[]
    for tag in ['rf','logit']:
        for mode in ['as_given','test_round','round_all','floor_all']:
            d=c.copy()
            if mode=='round_all':d.age=d.age.round()
            if mode=='test_round':d.loc[~t,'age']=d.age[~t].round()
            if mode=='floor_all':d.age=np.floor(d.age)
            scores={}
            for z,k in [('nefl',['NEFL']),('full',PANEL)]:
                m=pd.concat([d,v[k]],axis=1).values
                model=algo(tag)
                model.fit(m[t],g[t])
                pred=model.predict_proba(m)[:,1]
                scores[z]=pred
                if mode=='test_round':
                    oof=cached[z]
                else:
                    oof=np.full(t.sum(),np.nan)
                    for i,j in splits:
                        f=algo(tag)
                        f.fit(m[t][i],g[t][i])
                        oof[j]=f.predict_proba(m[t][j])[:,1]
                    assert np.isfinite(oof).all()
                    if mode=='as_given':
                        if z=='nefl':cached={}
                        cached[z]=oof.copy()
                for level in [.9,.95]:
                    cut=np.quantile(oof[g[t]==0],level,method='higher')
                    passed=pred>cut
                    for name,b in cases:
                        op.append(dict(method=tag,mode=mode,model=z,target=level,
                              train_oof_specificity=np.mean(oof[g[t]==0]<=cut),
                              set=name,cases=g[b].sum(),controls=(1-g[b]).sum(),
                              TP=passed[b&(g==1)].sum(),FP=passed[b&(g==0)].sum()))
            for i,(name,b) in enumerate(cases):
                ng=g[b]
                rng=np.random.default_rng(7500+i)
                def wt(n):
                    return np.vstack([np.ones((1,n)),rng.multinomial(n,np.ones(n)/n,size=5000)])
                x,w=wt(ng.sum()),wt((1-ng).sum())
                for region in [1.,.1,.05]:
                    l,h=[estimates(scores[k][b],ng,x,w,region)for k in ['nefl','full']]
                    gap=h-l
                    q=np.quantile(gap[1:],[.025,.975])
                    rows.append(dict(method=tag,mode=mode,set=name,max_FPR=region,
                         nefl=l[0],full=h[0],difference=gap[0],lo=q[0],hi=q[1]))
    b=pd.DataFrame(rows)
    r=pd.DataFrame(op)
    b.to_csv(out/'region.csv',index=False,float_format='%.9g')
    r.to_csv(out/'operating.csv',index=False,float_format='%.9g')
    print(b[(b['mode']=='as_given')&(b['set'].isin(['Testing','Evaluation']))].round(4).to_string(index=False))
    print(b[(b['set']=='Testing')&(b.max_FPR==1)].round(4).to_string(index=False))
    print(r[(r['mode']=='as_given')&r['set'].isin(['Testing','Evaluation'])].round(4).to_string(index=False))


if __name__=='__main__':
    f,out=sys.argv[1:]
    y,v,s,shared=tables(f)
    run(y,v,Path(out))
