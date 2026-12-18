"""P59e,f,i. Conditional co-detection and sample sensitivity in mouse muscle.
No read-level data are saved. A stratum is entirely within one mouse.
"""
from cells import *
from itertools import product
PRIMARY='Map3k14 Nfkb2 Relb'.split()
REF='Tbp Hprt Polr2a Ppia'.split()
OTHER='Eda Nfkbia Traf2 Traf3 Tnfrsf12a Uchl1 Sln Chrng Ankrd1 Runx1 Myog Col22a1'.split()
PAIRS=[('Eda2r',g) for g in PRIMARY+REF+OTHER]+[
       ('Sln','Chrng'),('Runx1','Chrng'),('Sln','Runx1'),('Uchl1','Ankrd1'),
       ('Uchl1','Sln'),('Map3k14','Nfkb2'),('Relb','Nfkb2'),('Eda','Edar')]
FILT=list(product([300,500],[.05,.1,.2,1.]))


def gates(z,main,alt):
    muscle=main.isin(clusters.myo)
    dual=muscle&alt.isin(clusters.myo)&z.struct
    return {'all':np.ones(len(z),bool),'struct':z.struct,'muscle':muscle,'dual':dual,
            'omitMTJ':dual&main.ne('MTJ')&alt.ne('MTJ'),
            'not_muscle':~muscle&~alt.isin(clusters.myo)&~z.struct}


def bins(z,minus,scale=2):
    counts=z[minus].to_numpy()
    depth=z.umi.to_numpy()-counts.sum(axis=1)
    number=z.genes.to_numpy()-(counts>0).sum(axis=1)
    # Non-mitochondrial targets only.
    assert min(number)>0 and min(depth)>0
    size=np.floor(np.log2(depth)*scale).astype('int32')
    complexity=np.floor(np.log2(number)*scale).astype('int32')
    mito=np.searchsorted([.01,.03],z.mito.to_numpy()/depth)
    assert max(complexity)<64 and max(size)<128
    return (size*64+complexity)*3+mito


def compare(z,ix,code,a,b):
    # Exact expectation over all shuffles of B within strata. The conditional
    # variance is descriptive. No independent-nucleus test of genotype.
    va=z[a].to_numpy()[ix]>0
    vb=z[b].to_numpy()[ix]>0
    mouse=z.i.to_numpy()[ix]
    c=code[ix]
    key,grp=np.unique(c,return_inverse=True)
    count=lambda q:np.bincount(grp,weights=q)
    n=np.bincount(grp)
    k=count(va);r=count(vb)
    observed=count(va&vb)
    pred=k*r/n
    variance=pred*(n-r)*(n-k)/(n*np.maximum(n-1,1))
    varying=(k>0)&(k<n)&(r>0)&(r<n)
    j=(count(mouse)/n).round().astype(int)
    assert np.array_equal(j[grp],mouse)
    f=lambda w:np.bincount(j,weights=w,minlength=6)
    return pd.DataFrame(dict(mouse=range(6),n=f(n),pos_a=f(k),pos_b=f(r),observed=f(observed),
        expected=f(pred),variance=f(variance),informative=f(n*varying),
        movable_positives=f(k*varying),eligible_pairs=f(varying),strata=f(n>0)))


def together(z,main,alt,graph,out):
    ix=eligible(z)
    tags=gates(z,main,alt)
    modes=[('all_unadjusted','all',None,0),('all','all',None,2),
           ('structure','struct',None,2),('classes','muscle',main,2),
           ('binary','binary',alt,2),('graph','graph',graph,2),
           ('omitMTJ','omitMTJ',main,2),('finer','muscle',main,3)]
    tags['binary']=alt.isin(clusters.myo)
    tags['graph']=graph.isin(clusters.myo)
    data=[]
    for a,b in PAIRS:
        keys={0:np.zeros(len(z),dtype=int)}
        for v in (2,3):keys[v]=bins(z,[a,b],v)
        for name,sel,cls,step in modes:
            keep=ix&tags[sel]
            t=np.zeros(len(z),int) if cls is None else pd.factorize(cls)[0]
            code=(z.i.to_numpy()*32+t)*30000+keys[step]
            assert max(t)<32 and min(t[keep])>=0 and max(keys[step])<30000
            r=compare(z,keep,code,a,b)
            data.append(r.assign(a=a,b=b,gate=name))
    x=pd.concat(data,ignore_index=True)
    x['arm']=np.where(x.mouse<3,'WT','AR113Q')
    x['excess']=x.observed-x.expected
    x['ratio']=x.observed/x.expected.replace(0,np.nan)
    x['delta']=x.excess/x.pos_a.replace(0,np.nan)
    x.to_csv(out/'co_mouse.csv',index=False,float_format='%.9g')
    r=x.groupby(['a','b','gate','arm'])
    q=r[['observed','expected','n','pos_a','pos_b','informative','variance']].sum()
    q['excess_per_100']=r.delta.mean()*100
    q['positive_mice']=r.excess.agg(lambda v:(v>1e-10).sum())
    q['ratio']=q.observed/q.expected.replace(0,np.nan)
    q.to_csv(out/'co_arm.csv',float_format='%.9g')
    return x,q


def differences(z,main,alt,d,out):
    panel=sorted(set(d.index)|set(ANCHOR+REF+PRIMARY+OTHER+['Traf2','Traf3','Nfkbia','Edar']))
    output=[]
    for low,mt in FILT:
        ix=eligible(z,low,mt)
        for gate,mask in gates(z,main,alt).items():
            cols=panel if gate=='all' else [j for j in panel if j not in d.index or j in PLOT]
            s=z.loc[ix&mask]
            by=s.groupby('i')
            n=by.size()
            assert list(n.index)==list(range(6))
            cnt=by[cols].sum()
            den=by.umi.sum()
            det=s[cols].gt(0).groupby(s.i).sum()
            cpm=cnt.div(den,axis=0)*1e6
            frac=det.div(n,axis=0)
            wt,ar=slice(0,3),slice(3,6)
            pool=lambda k:det.iloc[k].sum()/n.iloc[k].sum()
            diff=pool(ar)-pool(wt)
            q=pd.DataFrame(dict(pool=diff,positive=det.sum(),mut_pos=det.iloc[ar].sum(),
                equal=frac.iloc[ar].mean()-frac.iloc[wt].mean(),mut_avg=frac.iloc[ar].mean(),
                wt_avg=frac.iloc[wt].mean(),lowest_delta=frac.iloc[ar].min()-frac.iloc[wt].max(),
                cpm_diff=cpm.iloc[ar].mean()-cpm.iloc[wt].mean(),
                cpm_delta=cpm.iloc[ar].min()-cpm.iloc[wt].max(),
                wt_cpm=cpm.iloc[wt].mean(),mut_cpm=cpm.iloc[ar].mean(),
                wt_umi=cnt.iloc[wt].sum(),mut_umi=cnt.iloc[ar].sum(),
                wt_largest=cnt.iloc[wt].max(),mut_largest=cnt.iloc[ar].max()))
            q.index.name='gene'
            output.append(q.reset_index().assign(low=low,mt=mt,gate=gate,smallest=n.min(),n=n.sum()))
    u=pd.concat(output,ignore_index=True)
    u.to_csv(out/'contrasts.csv',index=False,float_format='%.9g')
    v=u.loc[u.gate.eq('all')&u.gene.isin(d.index)].join(d,on='gene')
    for k in ['pool','equal']:
        sig=(v[k+'_lo']>1e-10).astype(int)-(v[k+'_hi']< -1e-10).astype(int)
        v[k+'_sign']=sig
        v[k+'_match']=np.where(sig!=0,sig*v[k]>0,np.nan)
        v[k+'_inside']=v[k].between(v[k+'_lo']-1e-10,v[k+'_hi']+1e-10)
    v.to_csv(out/'directions_checked.csv',index=False,float_format='%.10g')
    print(v.groupby(['low','mt'])[['pool_match','equal_match','pool_inside','equal_inside']].sum())
    return u,v
