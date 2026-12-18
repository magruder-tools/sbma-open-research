"""P59e/f post hoc checks. Condition on inclusive depth instead of residual
depth to compare single-gene results against thousands of other transcripts.
"""
from matched import *


def common(z,mask,step):
    use=mask&eligible(z)
    ii=z.i.values[use]
    key=bins(z,[],step)
    labels=key[use]
    _,idx=np.unique(labels,return_inverse=True)
    n=np.zeros((6,idx.max()+1))
    np.add.at(n,(ii,idx),1)
    low=n.min(axis=0)
    low[low<3]=0
    h=low/low.sum()
    w=np.zeros(len(z))
    w[use]=h[idx]/n[ii,idx]
    assert np.allclose(np.bincount(z.i,w),1)
    return w


def background(folder,z,main,alt,out):
    masks=gates(z,main,alt)
    keys=[('struct',2),('omitMTJ',2),('omitMTJ',3),('not_muscle',2)]
    ws={k:common(z,masks[k[0]],k[1]) for k in keys}
    sample=[]
    for i,arm,x,ann in matrices(folder):
        y,g,meta=qc(x,ann)
        assert np.all(z[z.i==i].umi.values==meta.umi.values)
        select=ann.gene.isin(ann.gene.drop_duplicates(keep=False))&~ann.gene.str.startswith('mt-')
        dat=x[select.to_numpy()].tocsc()
        expressed=dat.getnnz(axis=1)>=2
        obs=dat.astype(bool)
        for key,w in ws.items():
            t=w[z.i.values==i]
            rate=obs @ t
            val=1e6*(dat @ t)/(t @ meta.umi.to_numpy())
            rate[~expressed]=0
            val[~expressed]=0
            sample.append(pd.DataFrame(dict(gene=ann.gene[select],i=i,rate=rate,cpm=val,gate=key[0],step=key[1])))
    x=pd.concat(sample,ignore_index=True)
    rows=[]
    for (gate,step),a in x.groupby(['gate','step']):
        det=a.pivot(index='gene',columns='i',values='rate')
        val=a.pivot(index='gene',columns='i',values='cpm')
        assert not val.isna().any().any() and not det.isna().any().any()
        watch=FOCUS+REF+['Myh4','Pdgfra','Pecam1','Aldh3a1','Tnfrsf12a','Ttn','Neb','Mymk']
        for basis,subset in [('wt',[0,1,2]),('joint',list(range(6)))]:
            da=det[subset].mean(axis=1)
            ca=val[subset].mean(axis=1)
            ref=~val.index.isin(watch)&(da>0)&(ca>0)
            for g in watch:
                dist=np.hypot(np.log2((da+.0005)/(da[g]+.0005)),
                             np.log2((ca+.1)/(ca[g]+.1)))
                near=dist[ref].nsmallest(200)
                for kind,v,pseudo in [('detection',det,.0005),('cpm',val,.1)]:
                    wt=v[[0,1,2]].mean(axis=1)
                    q=v[[3,4,5]].mean(axis=1)
                    fc=np.log2((q+pseudo)/(wt+pseudo))
                    ctl=fc.loc[near.index]
                    rows.append(dict(gate=gate,step=step,basis=basis,gene=g,measure=kind,wt=wt[g],
                          mutant=q[g],log2fc=fc[g],median=ctl.median(),p10=ctl.quantile(.1),p90=ctl.quantile(.9),
                          below=(ctl<fc[g]).sum(),above=(ctl>fc[g]).sum(),ctl_n=len(near),
                          reference_pooled=nth(fc[ref],fc[g]),n_all=ref.sum(),distance_max=near.max()))
    u=pd.DataFrame(rows)
    u.to_csv(out/'background.csv',index=False,float_format='%.9g')
    return u


def nth(y,x):
    return ((y<x).sum()+.5*(y==x).sum())/len(y)


if __name__=='__main__':
    with threadpool_limits(limits=1):
        folder,cache,out=map(Path,sys.argv[1:])
        z,lists,d,act=read(folder,cache,out)
        mean,binary,_=scores(z,lists)
        background(folder,z,mean.idxmax(axis=1),binary.idxmax(axis=1),out)
