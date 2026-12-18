"""P59e,f,j. Equalize capture opportunity across all six muscle samples."""
from overlap import *
FOCUS='Eda2r Nfkb2 Map3k14 Relb Eda Sln Uchl1 Chrng Myog Ankrd1 Runx1 Col22a1'.split()


def standardized(z,main,alt,out):
    panel=FOCUS+REF+['Myh4','Pdgfra','Pecam1']
    panel=sorted(set(panel))
    variants=gates(z,main,alt)
    results=[]
    # Repeat with two widths. A weighting stratum needs at least
    # three structural (or otherwise eligible) nuclei in EACH mouse.
    for gate in ('all','struct','omitMTJ','not_muscle'):
        ix=variants[gate]&eligible(z)
        for step in [2,3]:
            for gene in panel:
                key=bins(z,[gene],step)
                group=z.i.values[ix]
                val=z[gene].values[ix].astype(float)
                depth=z.umi.values[ix].astype(float)
                _,j=np.unique(key[ix],return_inverse=True)
                n=np.zeros((6,j.max()+1))
                np.add.at(n,(group,j),1)
                mix=n.min(axis=0)
                mix[mix<3]=0
                if mix.sum()==0:continue
                target=mix/mix.sum()
                w=target[j]/n[group,j]
                assert np.allclose(np.bincount(group,w),1)
                for i in range(6):
                    t=group==i
                    ww=w[t]
                    results.append(dict(gene=gene,gate=gate,scale=step,i=i,support=int(mix.sum()),
                        strata=(mix>0).sum(),n=t.sum(),in_common=(ww>0).sum(),effective=1/(ww**2).sum(),
                        detected=ww @ (val[t]>0),cpm=1e6*(ww @ val[t])/(ww @ depth[t]),
                        umi=ww @ depth[t],rate=(val[t]>0).mean(),raw=val[t].sum()))
    x=pd.DataFrame(results)
    x.to_csv(out/'standard_mouse.csv',index=False,float_format='%.9g')
    return x


def upper(z,scores,main,alt,out):
    results=[]
    controls=['Col22a1','Tigd4','Adamts20','Col24a1']
    for low,mt in FILT:
        ix=eligible(z,low,mt)&z.struct
        # External scores are calibrated per sample in the default structural set.
        # Compare to the mixture of the six sample distributions with equal weights.
        d=scores.loc[ix].copy()
        mask=z.loc[ix,'i']
        wt=1/mask.groupby(mask).transform('size')/6
        upper=pd.DataFrame(index=d.index)
        for k in d:
            y=d[k]
            o=y.argsort().to_numpy()
            c=wt.iloc[o].cumsum().to_numpy()
            for t in [.95,.99,.995]:
                threshold=y.iloc[o[np.searchsorted(c,t)]]
                upper[k+'_'+str(t)]=y>threshold
        q=z.loc[ix,controls].gt(0)
        upper=pd.concat([upper,q],axis=1)
        upper['two_of_four']=q.sum(axis=1)>=2
        upper['mean']=main.loc[ix].eq('MTJ')
        upper['binary']=alt.loc[ix].eq('MTJ')
        upper['both']=upper['mean']&upper['binary']
        upper['joint']=upper['mean']&q.Col22a1
        upper['mean_missing']=upper['mean']&~q.Col22a1
        for i,t in upper.groupby(mask):
            q=pd.DataFrame(dict(count=t.sum(),rate=t.mean())).rename_axis('rule').reset_index()
            results.append(q.assign(low=low,mt=mt,i=i,n=len(t)))
    r=pd.concat(results,ignore_index=True)
    r.to_csv(out/'upper.csv',index=False,float_format='%.9g')
    return r
