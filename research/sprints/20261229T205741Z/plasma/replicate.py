"""Conjunction evidence for direction and minimum common effect at two sites.
Use Python with assertions enabled. Uses the published log2 estimates, SE and
effective t reference recovered from t and P. No subject-level refitting.
"""
import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t,pearsonr,spearmanr,false_discovery_control
from scipy.special import stdtridf
from crosswalk import HERE,source,save,LABS
WB="jci.insight.176383.sdval.xlsx"
def holm(p):
    p=np.asarray(p)
    k=np.argsort(p)
    a=np.empty_like(p,dtype=float)
    a[k]=np.minimum(1,np.maximum.accumulate(p[k]*np.arange(len(k),0,-1)))
    return a
def corrections(p):
    return dict(bonf=np.minimum(1,p*len(p)),holm=holm(p),
        by=false_discovery_control(p,method='by'),bh=false_discovery_control(p,method='bh'))
def frame(folder):
    x=pd.read_excel(source(folder,WB),sheet_name=1,header=1)
    x=x[~x.Protein.isin(LABS)].copy()
    x['df']=stdtridf(x.P/2,-abs(x.t))
    assert np.max(abs(t.sf(abs(x.t),x.df)*2-x.P))<1e-8
    assert np.allclose(x.t,x.Log2FoldChange/x.se)
    assert x.df.min()>10
    a,b=(x[x.Study==s].drop(columns='Study').set_index('Protein').sort_index() for s in ('NIH','UCL'))
    assert set(a.index)-set(b.index)=={'ARHGAP25','SMAD1'} and b.index.isin(a.index).all()
    assert a.index.is_unique and b.index.is_unique and len(b)==2923
    for v in [a,b]:
        assert np.allclose(false_discovery_control(v.P),v.padj)
        v['hit']=v.padj.lt(.05)&v.AboveLOD.gt(50)
    assert [a.hit.sum(),b.hit.sum()]==[185,280]
    a=a.loc[b.index]
    return a,b
def joint(a,b,out):
    n=len(a)
    sites=['NIH','UCL']
    effects=np.stack([v.Log2FoldChange for v in (a,b)])
    se=np.stack([v.se for v in (a,b)])
    df=np.stack([v.df for v in (a,b)])
    lo=np.minimum(a.AboveLOD,b.AboveLOD)
    d=pd.DataFrame(dict(Protein=a.index,NIH=effects[0],UCL=effects[1],min_LOD=lo,
        selected=(a.hit&b.hit&(effects.prod(0)>0)))).set_index('Protein',drop=True)
    assert d.selected.sum()==40
    q=t.isf(.05/(2*n),df)
    raw=np.stack([effects.min(0),(-effects).min(0)])
    lower=np.stack([(effects-se*q).min(0),(-effects-se*q).min(0)])
    d['floor']=raw.max(0)
    d['bound']=lower.max(0)
    d['lower_direction']=np.where(lower.argmax(0)==0,'up','down')
    totals=[]
    for margin in [0,.25,.5,1]:
        name='m'+str(int(100*margin))+'_'
        # Union null within direction. Larger site-specific P tests the conjunction.
        score=np.stack([t.sf((sign*effects-margin)/se,df).max(0) for sign in [1,-1]])
        if margin==0:
            assert np.allclose(np.minimum(1,score.min(0)*2),np.where(effects.prod(0)>0,np.maximum(a.P,b.P),1.),rtol=1e-7,atol=1e-13)
        adj=corrections(score.ravel())
        d[name+'direction']=np.where(score.argmin(0)==0,'up','down')
        d[name+'raw_2dir']=np.minimum(1,2*score.min(0))
        for k,u in adj.items():
            # Both directions entered before taking min at reporting.
            v=u.reshape((2,n)).min(0)
            d[name+k]=v
            assert np.all((u.reshape(2,n)<.05).sum(0)<=1)
            if k=='bonf':assert np.all((v<.05)==(d.bound>margin))
            for threshold in [-1,50,80,90]:
                keep=lo.gt(threshold) if threshold<=50 else lo.ge(threshold)
                good=(v<.05)&keep
                totals.append(dict(margin=margin,correction=k,min_LOD=threshold,n=int(keep.sum()),hits=int(good.sum()),
                                   up=int((good&d.NIH.gt(0)).sum()),down=int((good&d.NIH.lt(0)).sum()),
                                   in40=int((good&d.selected).sum()),outside40=int((good&~d.selected).sum())))
    save(totals,out,'joint_counts')
    d=d.sort_values('bound',ascending=False)
    save(d.loc[(d.m0_bh<.05)|d.selected].reset_index(),out,'joint_screen')
    # Site-specific precision and reference df for auditing the two-site screen.
    tiny=(d.m0_bh<.05)|d.selected
    h=a.join(b,lsuffix='_NIH',rsuffix='_UCL').loc[tiny]
    save(h.reset_index(),out,'joint_inputs')
    return d
def summaries(a,b,out):
    v=a.Log2FoldChange;w=b.Log2FoldChange
    s=(v*w>0)
    flag=(a.hit&b.hit)
    rows=[]
    for key,mask in [('all',v.notna()),('site_NIH',a.hit),('site_UCL',b.hit),('both',flag),('neither',~(a.hit|b.hit)),
                     ('outside46',~flag),('off40',~(flag&s)),('off_largest_1pct',v.abs().rank(pct=True).lt(.99)&w.abs().rank(pct=True).lt(.99)),
                     ('NIH_top1pct_removed',v.abs().rank(pct=True).lt(.99)),('UCL_top1pct_removed',w.abs().rank(pct=True).lt(.99))]:
        for threshold in [-1,50,80,90]:
            lo=np.minimum(a.AboveLOD,b.AboveLOD)
            ok=mask&(lo.gt(threshold) if threshold<=50 else lo.ge(threshold))
            for what,raw in [('log2',(v,w)),('t',(a.t,b.t))]:
                x,y=(c[ok] for c in raw)
                plus,minus=(x>0).mean(),(y>0).mean()
                centr=(x-x.median())*(y-y.median())
                rows.append(dict(selection=key,measure=what,LOD=threshold,n=len(x),same=int(((x*y)>0).sum()),same_fraction=((x*y)>0).mean(),
                            positive_NIH=plus,positive_UCL=minus,chance_with_fixed_marginals=plus*minus+(1-plus)*(1-minus),
                            median_NIH=x.median(),median_UCL=y.median(),above_or_below_own_medians=((centr>0).sum()/max(1,(centr!=0).sum())),
                            pearson=pearsonr(x,y).statistic,spearman=spearmanr(x,y).statistic))
    save(rows,out,'concordance')
    rows=[]
    for screen,test,site in [(a,b,'NIH'),(b,a,'UCL')]:
        which=screen.hit
        p=t.sf(np.sign(screen.loc[which,'t'])*test.loc[which,'t'],test.loc[which,'df'])
        agree=(screen.loc[which,'t']*test.loc[which,'t']>0).values
        for k,x in {'unadjusted':p,**corrections(p)}.items():
            rows.append(dict(screen=site,other='UCL' if site=='NIH' else 'NIH',correction=k,selected=int(which.sum()),
                       signs_agree=int(agree.sum()),same_and_pass=int((agree&(x<.05)).sum()),
                       same_and_pass_with_LOD=int((agree&(x<.05)&test.loc[which,'AboveLOD'].gt(50).values).sum())))
    save(rows,out,'one_way')
if __name__=='__main__':
    path=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    path.mkdir(exist_ok=True,parents=True)
    a,b=frame(sys.argv[1]);d=joint(a,b,path)
    summaries(a,b,path)
    for x in ['m0_holm','m50_holm','m0_by','m0_bh']:
        z=d[(d[x]<.05)&(d.min_LOD>50)];print(x,len(z),' '.join(z.index[:14]))
    print(d[['NIH','UCL','min_LOD','bound']].head(10).round(3))
