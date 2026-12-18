"""L12h–i. Analyze published aggregate results with independent summaries of paired data."""
from archive import *


def full(d,meta,a):
    x=match(d,a)
    pairs=arms(meta)
    z=matrix(d,x)
    v={k:changes(z,p)for k,p in pairs.items()}
    return x,pairs,z,v


def contrast(a,b=None):
    est=a.mean()
    if b is None:
        test=stats.ttest_1samp(a,0)
        se=a.sem()
        med=a.median()
        signs=(a>0).sum()
        omit=(a.sum()-a)/(len(a)-1)
    else:
        est-=b.mean()
        test=stats.ttest_ind(a,b,equal_var=False)
        se=np.sqrt(a.sem()**2+b.sem()**2)
        med=a.median()-b.median()
        signs=np.nan
        omit=pd.concat([(a.sum()-a)/(len(a)-1)-b.mean(),
                        (b-b.sum())/(len(b)-1)+a.mean()],ignore_index=True)
    ci=test.confidence_interval()
    assert np.allclose(est/se,test.statistic)
    return pd.DataFrame(dict(mean=est,se=se,median=med,lo=ci.low,hi=ci.high,p=test.pvalue,
                q=stats.false_discovery_control(test.pvalue),positive=signs,leave_one_keeps_sign=(omit*est>0).sum()))


def randomized(a,b,n,seed):
    """Two-sided sign flips and random reallocations, no allocation sequence inferred."""
    x=a.to_numpy()
    y=b.to_numpy()
    r=np.zeros((3,x.shape[1]),int)
    # Exact within-arm sign flips with the first sign fixed
    totals=np.abs(np.stack([x.sum(axis=0),y.sum(axis=0),x.sum(axis=0)-y.sum(axis=0)]))
    for j in range(0,2**19,2**13):
        v=np.arange(j,j+2**13).reshape(-1,1)
        signs=1.-2.*((v>>np.arange(20))&1)
        r[0]+=(abs(signs @ x)>=totals[0]-1e-10).sum(axis=0)
        r[1]+=(abs(signs @ y)>=totals[1]-1e-10).sum(axis=0)
    # For the between-arm comparison use a Monte Carlo reference with 20+20
    rng=np.random.default_rng(seed)
    z=np.vstack([x,y])
    for j in range(0,n,5000):
        m=min(n-j,5000)
        signs=np.ones((m,40))
        idx=np.argpartition(rng.uniform(size=(m,40)),19,axis=1)[:,:20]
        np.put_along_axis(signs,idx,-1.,axis=1)
        r[2]+=(abs(signs @ z)>=totals[2]-1e-10).sum(axis=0)
    return [pd.Series(r[0]/2**19,index=a.columns),pd.Series(r[1]/2**19,index=a.columns),
            pd.Series((r[2]+1)/(n+1),index=a.columns)]


def summarize_all(d,meta,a,out):
    x,pairs,z,v=full(d,meta,a)
    c,b=[v[k] for k in ARMS]
    names=[k for k in FOCUS if k in c]
    tests=[contrast(c),contrast(b),contrast(c,b)]
    perm=randomized(c[names],b[names],200000,77157)
    q=stats.false_discovery_control(np.r_[tests[0].p,tests[1].p])
    fields=[]
    details=[]
    alignment=[]
    for j,(label,r)in enumerate(zip(ARMS+['CPA_minus_SPIRO'],tests)):
        sub=r.loc[names].copy()
        sub['randomized_p']=perm[j]
        if j<2:
            sub['q_two_arms']=pd.Series(np.split(q,2)[j],index=c.columns)
            sub['sign_p']=[stats.binomtest(int(k),20).pvalue for k in sub.positive]
            sub['published_estimate']=a.loc[names,'estimate_'+label]
            sub['published_q']=a.loc[names,'adj.p.value_'+label]
            s=meta[meta.arm.fillna('').str.startswith(label+'_')&(meta.file==j)]
            early=s.arm.str.endswith('baseline')
            alt=z.loc[s.index[~early]].mean()-z.loc[s.index[early]].mean()
            sub['phenotype_change']=alt.loc[names]
            obs=a.loc[r.index,'estimate_'+label]
            obs_sig=a.loc[r.index,'adj.p.value_'+label]<.05
            for nm,idx in [('unique',x.label),('exact',x[x.exact].label),
                           ('exact_high',x[x.exact&(abs(obs.reindex(x.label).to_numpy())>=.1)].label),
                           ('published_sig',r.index[obs_sig]),('panel',panel())]:
                y,az,other=obs.loc[idx],r.loc[idx,'mean'],alt.loc[idx]
                alignment.append(dict(arm=label,group=nm,n=len(y),r=az.corr(y),sd_rf=other.corr(y),
                    mae=(y-az).abs().mean(),sdrf_mae=(y-other).abs().mean(),swaps=sum(az*other<0),
                    same=sum(az*y>0),sdrf_same=sum(other*y>0),median_abs=(y-az).abs().median(),
                    spearman=az.corr(y,method='spearman'),sdrf_spearman=other.corr(y,method='spearman')))
        sub['contrast']=label
        fields.append(sub.reset_index().rename(columns={'label':'protein'}))
        for tag,idx in [('all',r.index),('exact',x[x.exact].label),('panel',panel())]:
            rr=r.loc[idx]
            sig=rr.q<.05
            details.append(dict(contrast=label,subset=tag,n=len(rr),below_zero=sum(rr['mean']<0),
                  bh=sum(sig),p05=sum(rr.p<.05),bh_below_zero=sum(sig&(rr['mean']<0)),
                  published_bh=sum(obs_sig.loc[idx])if j<2 else None,
                  common=sum(sig&obs_sig.loc[idx])if j<2 else None))
    for key,data in [('effects',pd.concat(fields,ignore_index=True)),('agreement',pd.DataFrame(alignment)),
                     ('screen',pd.DataFrame(details))]:
        data.to_csv(Path(out)/(key+'.csv'),index=False,float_format='%.8g')
    print(pd.DataFrame(details).to_string(index=False))
    print(tests[2].nsmallest(10,'q')[['mean','p','q']].to_string())
    return x,pairs,z,v


if __name__=='__main__':
    path,trial,out=sys.argv[1:]
    a=readtrial(trial)[1]
    d,meta=read(path)
    summarize_all(d,meta,a,out)
