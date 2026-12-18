"""L08. Diagnostic based on ordinary univariate genotype regressions.
One public reference retrieval, then group summaries only. Cross-check projection.
"""
import sys
import numpy as np
from project import prep,download,SITES,WEIGHTS

def summaries(a,b,pred,obs,terse=False):
    q=np.isfinite(a)&np.isfinite(b)&(a>0)&(b>0)
    res=np.log(b[q]/a[q])
    med=np.median(res)
    out=[q.sum(),np.corrcoef(a[q],b[q])[0,1],np.exp(med),
         np.median(np.abs(res-med)),np.quantile(abs(res-med),.9)]
    if not terse:
        t=q&np.isfinite(pred)
        out+=[(obs[t]*pred[t]>0).sum(),np.median(abs(obs[t]-pred[t])),
              1-((obs[t]-pred[t])**2).sum()/(obs[t]**2).sum()]
    return ' '.join(f'{v:.5f}' if not isinstance(v,(np.integer,int)) else str(v) for v in out)


def implied(values,df=1859):
    return np.array([1/(a['beta']**2+df*(a['se']**2)) if a else np.nan for a in values])


def model(g,anchor,group,stratum,weights=WEIGHTS):
    # Independent implementation using centered stratum counts.
    xvar=np.zeros(g.shape[0]);xy=xvar.copy()
    z=sum(weights.values())
    for key,v in weights.items():
        take=group==key
        for k in sorted(set(stratum[take])):
            x=g[:,take&(stratum==k)].astype(float)
            m=x.shape[1]
            sx=x.sum(axis=1)
            w=v/(take.sum()*z)
            xvar+=w*((x*x).sum(axis=1)-sx**2/m)
            xy+=w*((x*x[anchor]).sum(axis=1)-sx*sx[anchor]/m)
    return xvar,xy


def test(tags,g,panel,group,sex,x,y,seen):
    a=tags.index(SITES[1385699])
    q=[x[k] for k in tags]
    s=[y.get(k) for k in tags]
    yo=implied(q)
    ys=implied(s)
    b=np.array([v['beta'] for v in q])
    pos=np.array([v['bp'] for v in q])
    f=np.array([v['f'] for v in q])
    cis=np.array([v['kind']=='cis' for v in q])
    ar=(pos>=67543353)&(pos<=67730619)
    strong=np.array([v['p']<5e-8 for v in q])
    p=np.zeros(len(tags))
    for k,v in WEIGHTS.items():p+=v/sum(WEIGHTS.values())*g[:,group==k].mean(axis=1)
    ac=g.sum(axis=1)
    basic=(ac>=10)&(ac<=g.shape[1]-10)&(f>=.05)&(f<=.95)&(p>=.02)&(p<=.98)
    eligible=basic&~np.isin(pos,list(seen))
    mv,mc=model(g,a,group,panel)
    # Female copies are adjacent in the phased matrix. Build synthetic coding alternatives
    # for reference-panel sensitivity on real aggregate variant moments.
    start=np.r_[0,np.cumsum(np.where(sex=='male',1.,.5))[:-1]]
    first=np.flatnonzero(start==np.floor(start))
    ss=sex[first]
    assert len(first)==2504
    male=ss=='male'
    female=~male
    dose=g[:,first].copy()
    dose[:,female]+=g[:,first[female]+1]
    group2,panel2=group[first],panel[first]
    for code in [1,2]:
        val=dose.copy()
        val[:,male]*=code
        v,c=model(val,a,group2,np.char.add(panel2,ss))
        if code==1:sing=(v,c)
        else:doub=(v,c)
    allw={'all':1}
    pool=np.array(['all']*len(group))
    pv,pc=model(g,a,pool,pool,allw)
    raw=f*(1-f)
    raw_mix=p*(1-p)
    mg,mcc=model(g,a,group,group)
    fst=1-mg/np.maximum(raw_mix,1e-10)
    high=(fst>=np.quantile(fst[basic&cis],.75))
    print('panel matched input N and reference only')
    print('both matched cis, ratio O:S, r',sum(cis),np.quantile(yo[cis]/ys[cis],[0,.01,.5,.99,1]),np.corrcoef(yo[cis],ys[cis])[0,1])
    print('algorithm subset | N r scale MedAbsLog P90AbsLog | signs medianAE error_reduction')
    models=[('MESA_raw',3*raw,None),('mix_raw',3*raw_mix,None),('all_raw',3*pv,3*pc),
            ('mix_group',3*mg,3*mcc),('mix_panel',3*mv,3*mc),('male_0_1',*sing),('male_0_2',*doub)]
    for name,var,cov in models:
        pred=b[a]*np.divide(cov,var,where=var>1e-8,out=np.full(len(tags),np.nan)) if cov is not None else np.full(len(tags),np.nan)
        for label,mask in [('cis',basic&cis),('high',basic&cis&high),('lower',basic&cis&~high),
                           ('cis_score',eligible&cis),('AR',eligible&ar),('AR_strong',eligible&ar&strong),('trans',eligible&~cis)]:
            if label in ('AR','cis_score','AR_strong') and cov is None:continue
            print(name,label,summaries(yo[mask],var[mask],pred[mask],b[mask],cov is None))
        if cov is not None:
            print('named',name)
            for k in [SITES[1385699],SITES[6152],'X_54404242_T_C']:
                if k not in tags:continue
                i=tags.index(k)
                print(k,'pred,observed,implied Olink / Soma var',*(f'{v:.6f}' for v in [pred[i],b[i],var[i]/yo[i],var[i]/ys[i]]))
    print('high quartile cutoff',np.quantile(fst[basic&cis],.75))
    print('Soma',summaries(ys[basic&cis],(3*mv)[basic&cis],None,None,True))
    print('Frequency model per-tag implied residual variance on the same transformed scale')
    for v in [yo,ys]:
        t=basic&cis
        for u in [3*raw,3*mv,doub[0]]:
            print(np.quantile(u[t]/v[t],[.05,.5,.95]),sum(u[t]/v[t]>1))


def all_cis(x,y):
    tags=sorted(y)
    a=implied([x[k] for k in tags])
    b=implied([y[k] for k in tags])
    print('all cis',len(y),np.quantile(a/b,[0,.01,.5,.99,1]),np.corrcoef(a,b)[0,1])


if __name__=='__main__':
    x,y,c,seen=prep(*sys.argv[1:])
    all_cis(x,y)
    test(*download(c),x,y,seen)
