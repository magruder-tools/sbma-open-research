"""P52g. All single-source ranks plus exploratory matched assay panels."""
from challenge import *


def all_scores(a,d,t):
    u=np.zeros((4,t.shape[1]))
    tot=np.zeros(4)
    for train,y,ev in d:
        z=t[train]
        sign=np.sign(z[y==1].mean(0)-z[y==0].mean(0))
        for j,(i,k,q)in enumerate(ev):
            v=(t[i]-t[k])*sign
            wins=(v>1.e-10)+.5*(abs(v)<=1.e-10)
            u[2*j]+=wins.sum(axis=0)
            u[2*j+1]+=wins[q].sum(axis=0)
            tot[2*j]+=len(i)
            tot[2*j+1]+=q.sum()
    return (u/tot[:,None]).T


def background(f,target):
    a,z,l,g,ph=prepared(f)
    _,b,_,_,_=readmatrix(f)
    b=b.reset_index(drop=True)
    d=design(a,ph)
    idx=g[0][1]
    labels=['healthy','healthy_matched','ALS','ALS_matched']
    h=a.case==0
    x=np.column_stack([pd.get_dummies(a.loc[h,'pl'],dtype=float),a.loc[h,'age']/10,a.loc[h,'male']])
    y=z[h]
    beta=np.linalg.lstsq(x,y,rcond=None)[0]
    sd=np.sqrt(((y-x @ beta)**2).sum(axis=0)/(len(y)-x.shape[1]))
    assert np.all(sd>0)
    # Define matched pools from within-plate age and sex coefficients only.
    marks=pd.DataFrame({'age':beta[-2]/sd,'male':beta[-1]/sd,'spread':np.log(sd),
               'abov':(y>l[h]).mean(axis=0)})
    rank=marks.rank(pct=True)
    ix=b.assay.isin(PANEL)
    key=idx[b.loc[idx,'assay']=='NEFL'][0]
    tab=[]
    fits=[]
    rng=np.random.default_rng(170019)
    seen=all_scores(a,d,z)
    for n,klist in [('same_panel',[]),('demographics',['age','male']),('extended',list(marks.columns))]:
        def pool(j):
            keep=(b.panel==b.panel.at[j])&~ix
            if not klist:return np.flatnonzero(keep)
            distance=((rank[klist]-rank.loc[j,klist])**2).sum(axis=1)
            return distance[keep].nsmallest(30).index.to_numpy()
        pools=[pool(j)for j in idx]
        for label,ij in [('all',np.arange(len(b))),('same_panel',np.flatnonzero(b.panel==b.panel.at[key])),
                         ('demographics',pool(key)),('extended',pool(key))]:
            if label=='all' and n!='same_panel':continue
            if label!='all'and label!=n:continue
            for j,r in enumerate(labels):
                y0=seen[ij,j]
                tab.append(dict(matching=label,comparison=r,assays=len(ij),nefl=seen[key,j],
                            median=np.median(y0),upper95=np.quantile(y0,.95),at_least=(y0>=seen[key,j]-1.e-10).sum()))
        # Matched null panels, no repeated marker within a draw.
        values=[]
        for i in range(1000):
            chosen=[]
            for j in rng.permutation(len(pools)):
                w=pools[j]
                v=w[rng.integers(len(w))]
                while v in chosen:v=w[rng.integers(len(w))]
                chosen.append(v)
            values.append(evaluate(z[:,chosen],d)[0])
        v=np.array(values)
        true=evaluate(z[:,idx],d)[0]
        for j,r in enumerate(labels):
            w=v[:,j]
            fits.append(dict(matching=n,comparison=r,draws=len(v),panel=true[j],median=np.median(w),
                             upper95=np.quantile(w,.95),at_least=(w>=true[j]-1.e-10).sum()))
        print(n,flush=True)
    df=pd.DataFrame(tab)
    print(df.round(5).to_string(index=False))
    df.to_csv(target/'single.csv',index=False,float_format='%.9g')
    mf=pd.DataFrame(fits)
    print(mf.round(5).to_string(index=False))
    mf.to_csv(target/'sets.csv',index=False,float_format='%.9g')
    # Independent rank implementation comparison on all original inputs.
    for j in idx:assert np.allclose(seen[j],evaluate(z[:,[j]],d)[0],atol=1.e-7)


if __name__=='__main__':background(sys.argv[1],Path(sys.argv[2]))
