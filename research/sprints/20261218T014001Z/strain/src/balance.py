"""Sensitivity analyses for the distribution of alternate bases on mouse autosomes."""
import numpy as np, pandas as pd
six=[6,10,13,14,17,18]
def overlap(x):
    return len(set(np.argsort(x)[:6]+1).intersection(six))
def cor(x,y):
    u=x-np.mean(x);v=y-np.mean(y);d=(u@u*v.dot(v))**0.5
    return (u@v)/d if d>0 else np.nan
def row(x,y):
    assert np.isfinite(x).all() and np.isfinite(y).all() and len(x)==len(y)==19
    return dict(r=cor(x,y),RMS=np.sqrt(((x-y)**2).mean()),six_W=overlap(x),six_MN1=overlap(y),
                delta_6=y[5]-x[5],delta_13=y[12]-x[12],delta_14=y[13]-x[13])
def balance(sites,k,block='first',n=2000):
    # sites has chromosome, gene and two sets of alternate and reference hit totals at identical positions
    z=sites.reset_index(drop=True)
    for i in ['W','MN1']:
        z[i]=z[i+'_a']/(z[i+'_a']+z[i+'_b'])
    z=z.dropna(subset=['W','MN1'])
    w=z.groupby('chr')[['W','MN1']].mean()
    g=z.groupby(['chr','gene'])[['W','MN1']].mean()
    gg=g.groupby('chr').mean()
    assert len(w)==19 and len(gg)==19
    detail=[]
    base=dict(bases=k,block=block,shared=len(z),genes=len(g))
    def add(method,x,y,**extra):
        detail.append(dict(**base,method=method,summary='point',**row(x,y),**extra))
    add('shared sites',w.W.to_numpy(),w.MN1.to_numpy())
    add('genes equal',gg.W.to_numpy(),gg.MN1.to_numpy())
    # Leave out each gene in turn, weight other sites equally within chromosomes.
    agg=z.groupby(['chr','gene']).agg(n=('W','size'),W=('W','sum'),MN1=('MN1','sum'))
    c=agg.groupby('chr').sum()
    x=w.W.to_numpy().copy();y=w.MN1.to_numpy().copy()
    rows=[]
    for (j,gene),r in agg.iterrows():
        left=c.loc[j]-r
        if left.n==0:continue
        x1=x.copy();y1=y.copy();x1[j-1]=left.W/left.n;y1[j-1]=left.MN1/left.n
        rows.append(row(x1,y1))
    for method,t in [('drop one gene',pd.DataFrame(rows))]:
        for label,fn in [('minimum','min'),('maximum','max')]:
            detail.append(dict(**base,method=method,summary=label,**getattr(t,fn)().to_dict()))
    # Monte Carlo sampling with one vote per position per group. No resampling of mice or claims of independent reads.
    rng=np.random.default_rng(261218+k)
    by=[]
    for j,a in z.groupby('chr'):
        pp=a[['W','MN1']].to_numpy()
        draws=rng.random((n,len(a),2))<pp
        by.append(draws.mean(1))
    thin=np.stack(by,axis=1)
    tab=pd.DataFrame([row(t[:,0],t[:,1]) for t in thin])
    for q in [.025,.5,.975]:
        detail.append(dict(**base,method='one vote',summary=f'q{q:g}',**tab.quantile(q).to_dict()))
    details=pd.DataFrame(detail)
    # Record exact and strict overlap separately. A tie at the sixth rank is not an exact match.
    flags=[dict(**base,draws=n,all6_W=(np.max(thin[:,np.array(six)-1,0],axis=1)<np.min(thin[:,np.array([i for i in range(1,20) if i not in six])-1,0],axis=1)).mean(),
                all6_MN1=(np.max(thin[:,np.array(six)-1,1],axis=1)<np.min(thin[:,np.array([i for i in range(1,20) if i not in six])-1,1],axis=1)).mean())]
    resid=[]
    for scope,v in [('six',z[z.chr.isin(six)]),('others',z[~z.chr.isin(six)]),('all',z)]:
        for scale,r in [('sites',v),('genes',v.groupby(['chr','gene'])[['W','MN1']].mean().reset_index())]:
            score=r[['W','MN1']]
            t=score-r.groupby('chr')[['W','MN1']].transform('mean')
            resid.append(dict(**base,scope=scope,scale=scale,units=len(t),raw_r=cor(score.W.values,score.MN1.values),
                           within_chr_r=cor(t.W.values,t.MN1.values)))
    return details,pd.DataFrame(flags),pd.DataFrame(resid)
