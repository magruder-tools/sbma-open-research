"""Compare external protein patterns with SBMA estimates from both sites.
All prediction splits are by assay panel. Clinical cohorts are never held out.
"""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
import sys
from scipy.stats import spearmanr
from core import ROOT,clinical,experimental,davies,summary,save,START
from controls import combined

def initial(folder,out):
    c=clinical(folder)
    ref=c[(c.min_lod>50)&~c.seed].copy()
    x=ref.merge(experimental(folder),on='Protein',validate='1:1')
    y=ref.merge(davies(folder),on='Protein',validate='1:1')
    assert (len(x),len(y),y.extension.sum())==(1144,810,370)
    under=x[x.se_diff<=x.se_diff.median()]
    without_hundred=x.drop(x.beta_H.nlargest(100).index)
    rows=[];tails=[]
    for v in ['beta_H','beta_FTC']:
        for group,s in dict(main=x,remove40=x[~x.previous],above90=x[x.min_lod>90],lower_se_half=under,
                    drop_hundred_high_H=without_hundred,RBC=x[x.rbc],other=x[~x.rbc],
                    **dict(list(x.groupby('Panel')))).items():
            rows.append(summary(s,v,group))
        p='p_'+v.split('_')[-1]
        for name,sel in [('positive_nominal',(x[p]<.05)&(x[v]>0)),
                ('negative_nominal',(x[p]<.05)&(x[v]<0)),('not_nominal',x[p]>=.05)]:
            u=x[sel]
            tails.append(dict(signature=v,selection=name,n=len(u),median_gap=u['diff'].median(),
                percent_positive_gap=(u['diff']>0).mean()*100,percent_opposite=((u.NIH>0)&(u.UCL<0)).mean()*100))
    for group,s in dict(all_listed=y,listed_original=y[~y.extension],listed_new=y[y.extension],
                        listed_new_drop_joint=y[y.extension&((y.NIH_q>=.05)|(y.UCL_q>=.05))],
                        listed_positive=y[y.beta_D>0],listed_negative=y[y.beta_D<0]).items():
        rows.append(summary(s,'beta_D',group))
    save(out,'comparison',rows)
    save(out,'direction',tails)

def part(frame,feature,control,response='diff'):
    # Partial rank correlation with additive panel and dilution indicators.
    s=frame.dropna(subset=[feature,response]+control)
    effects=s[[feature,response]].rank().to_numpy()
    covs=np.column_stack([np.ones(len(s)),s[control].rank().to_numpy(),
        pd.get_dummies(s[['panel','dilution']]).to_numpy(float)])
    res=effects-covs @ np.linalg.lstsq(covs,effects,rcond=None)[0]
    return np.corrcoef(res.T)[0,1],len(s)

def contextual(a,out):
    assert a.score_ok.sum()==1100 and a.joint.sum()==46 and (a.joint&~a.previous).sum()==6
    assert not a[a.elig&a.new&a.score_ok].accession.isin(a.UniProt.dropna()).any()
    x=a[a.score_ok&a.elig]
    h=a[a.exp_ok&a.elig]
    controls=['platelet','below','cv','qc','base','bmi','season','fasting']
    rows=[];split=[]
    groups=dict(all=x,old=x[~x.new],new=x[x.new],platelet_positive=x[x.platelet],
                platelet_negative=x[~x.platelet],outside_joint=x[~x.joint],
                above90=x[x.min_lod>90],old_both=x[x.exp_ok],all_new_detection=a[a.new&a.score_ok&~a.seed])
    for name,s in groups.items():
        counts=s.cells
        for var,other in [('beta_D','cells'),('cells','beta_D')]:
            for method,ctrl in [('panel_dilution',[]),('plus_other',[other]),
                 ('plus_technical',[other]+controls),('plus_precision',[other]+controls+['se_diff']),
                 ('plus_SomaScan',[other]+controls+['se_diff','soma_H','soma_FTC'])]:
                g=s[s.clean_id] if method=='plus_SomaScan' else s
                value,n=part(g,var,ctrl)
                rows.append(dict(group=name,predictor=var,adjust=method,n=n,rho=value))
        split.append(summary(s,'beta_D',name))
        split.append(summary(s,'cells',name))
    for name,s in x.groupby('panel'):
        split.extend([summary(s,'beta_D',name),summary(s,'cells',name)])
    for name,s in [('strict_exp',h),('strict_both',x[x.exp_ok])]:
        scores=['beta_H','beta_FTC','cells']+(['beta_D'] if name=='strict_both' else [])
        for var in scores:
            other=[w for w in scores if w!=var]
            value,n=part(s,var,other+controls+['se_diff'])
            rows.append(dict(group=name,predictor=var,adjust='other_signatures_plus_precision',n=n,rho=value))
    save(out,'partial',rows)
    save(out,'by_group',split)
    # Report the limited set of original joint hits, without replicating external assay tables.
    hits=a[a.joint].copy()
    hits['agreement']=np.where(hits.previous,'same','opposite')
    hits['listed_Davies']=hits.score_ok
    hits['blood_added_percent']=100*hits.cells
    hits['listed_Candia_nominal']=np.where(hits.exp_ok,np.where(hits.p_H<.05,'yes','no'),'unmatched')
    keep=['Protein','panel','NIH','UCL','agreement','listed_Davies','blood_added_percent','platelet','listed_Candia_nominal']
    save(out,'joint_hits',hits[keep].sort_values(['agreement','Protein']))
    tally=[]
    for group,s in [('joint_same',hits[hits.previous]),('joint_opposite',hits[~hits.previous]),('all',a[a.elig]),
                  ('new',a[a.new&a.elig]),('new_no_joint',a[a.new&a.elig&~a.joint])]:
        for label,u in [('listed',s[s.score_ok]),('other',s[~s.score_ok])]:
            tally.append(dict(group=group,table=label,n=len(u),NIH_up_UCL_down=u.opp.sum(),
                 median_gap=u['diff'].median(),median_cells=u.cells.median(),platelet_list=u.platelet.sum()))
    save(out,'membership',tally)

def predict(train,test,columns):
    # Training-only empirical CDF. Score ranks use midpoint for tied features.
    def matrix(data):
        inputs=[np.ones(len(data))]
        for col in columns:
            vals=np.sort(train[col].to_numpy(float))
            v=data[col].to_numpy(float)
            assert np.isfinite(v).all() and np.isfinite(vals).all()
            inputs.append((np.searchsorted(vals,v,'left')+np.searchsorted(vals,v,'right'))/(2*len(vals))-.5)
        return np.column_stack(inputs)
    return matrix(test) @ np.linalg.lstsq(matrix(train),train['diff'].to_numpy(),rcond=None)[0]

def performance(train,test,cols,model,scheme,held):
    pred=predict(train,test,cols)
    err=pred-test['diff'].to_numpy()
    rho=spearmanr(pred,test['diff']).statistic if np.ptp(pred)>1e-9 else np.nan
    return dict(scheme=scheme,held=held,model=model,train_n=len(train),n=len(test),mae=np.mean(abs(err)),
        rmse=np.mean(err**2)**.5,bias=err.mean(),rho=rho)

def panels(a,out):
    listed=a[a.elig&a.score_ok]
    models={'constant':[],'hemolysis':['beta_D'],'blood':['cells'],'both':['beta_D','cells'],
            'blood_technical':['cells','platelet','below','cv','qc','base','season','fasting','bmi']}
    models['both_technical']=['beta_D']+models['blood_technical']
    rows=[]
    for hold,subset in [('new',listed[listed.new]),('old',listed[~listed.new]),('either',listed),
                        ('new_no_joint',listed[listed.new&~listed.joint])]:
        for panel,test in subset.groupby('panel'):
            train=subset[subset.panel!=panel]
            for name,cols in models.items():
                rows.append(performance(train,test,cols,name,hold,panel))
    for new,label in [(True,'old_to_new'),(False,'new_to_old')]:
        train=listed[listed.new!=new]
        test=listed[listed.new==new]
        for name,cols in models.items():
            rows.append(performance(train,test,cols,name,label,'generation'))
    # Membership is available even though the unselected coefficients are not.
    subset=a[a.new&a.elig]
    for panel,test in subset.groupby('panel'):
        train=subset[subset.panel!=panel]
        for name,cols in [('constant',[]),('listed',['score_ok']),('blood',['cells']),
                          ('listed_blood',['score_ok','cells'])]:
            rows.append(performance(train,test,cols,name,'all_new',panel))
    tab=pd.DataFrame(rows)
    save(out,'holdouts',tab)
    pooled=[]
    for (scheme,model),q in tab.groupby(['scheme','model']):
        pooled.append(dict(scheme=scheme,model=model,n=q.n.sum(),mae=np.average(q.mae,weights=q.n),
            rmse=np.average(q.rmse**2,weights=q.n)**.5,bias=np.average(q.bias,weights=q.n),
            panels=len(q),median_within_split_rho=q.rho.median() if q.rho.notna().any() else None))
    save(out,'prediction',pooled)

if __name__=='__main__':
    assert __debug__
    dest=Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'results'
    initial(sys.argv[1],dest)
    frame=combined(sys.argv[1])
    contextual(frame,dest)
    panels(frame,dest)
    print('Completed comparisons of assay effects and held-out panels.')
