"""X08g. Conditional randomization sensitivity on a linear score, with planted signals."""
from x8 import *
import math

def allocations(n=8,k=3):
    T=np.ones((math.comb(n,k),n))
    T[np.arange(len(T))[:,None],np.array(list(it.combinations(range(n),k)))]=0
    W=T/(n-k)-(1-T)/k
    return T,W

def inversion(W,t,s,alpha):
    # A candidate shift b implies the fixed vector s-b*t under the sharp null.
    # Every other assignment j qualifies iff b is between the two roots.
    a=W @ s; f=W @ t
    assert np.isclose(f[0],1) and (abs(f[1:])<1).all()
    lo=(a[0]-a[1:])/(1-f[1:])
    hi=(a[0]+a[1:])/(1+f[1:])
    l=np.minimum(lo,hi); h=np.maximum(lo,hi)
    assert (l<=a[0]+1e-12).all() and (h>=a[0]-1e-12).all()
    m=int(len(f)*alpha)  # need m *other* assignments in addition to observed
    x=np.sort(l)[m-1]; y=np.sort(h)[-m]
    counts=lambda b: (np.abs(W @ (s-b*t))>=abs(a[0]-b)-1e-10).sum()
    assert min(counts(x),counts(y))>len(W)*alpha
    assert max(counts(x-1e-6),counts(y+1e-6))<=len(W)*alpha
    return x,y

def planted(W,T,s,delta):
    obs=s+T*delta
    a=obs @ W.T
    passes=(abs(a)>=abs(a.diagonal()[:,None])-1e-10).sum(1)
    assert np.allclose(a.diagonal(),W @ s+delta)
    return (passes<=.05*len(W)).sum()

def ols(v,x):
    return v-x @ np.linalg.lstsq(x,v,rcond=None)[0]

def score_fit(v,log_tr,keys,z,ztest):
    y=log_tr.loc[v.index].values
    X=np.c_[np.ones(len(v)),v[keys].to_numpy()]
    r=ols(z,X)
    s=r @ y/(r @ r)
    s-=s.mean()
    T,W=allocations()
    delta=(W @ s)[0]
    assert np.isclose(np.linalg.lstsq(np.c_[X,z],v.treatment.values,rcond=None)[0][-1],delta)
    lo,hi=inversion(W,T[0],s,.05)
    l,h=inversion(W,T[0],s,.10)
    gain=r @ ztest/(r @ r)
    a=abs(W @ s)
    centered=s-delta*T[0]
    f={'genes':len(v),'shift':delta,'lo95':lo,'hi95':hi,'lo90':l,'hi90':h,
       'as_extreme':(a>=abs(delta)-1e-10).sum(),'n':len(a),
       'ref_variance_removed':1-(r @ r)/np.sum((z-z.mean())**2),
       'gain':gain,'cos_resid':r @ ols(ztest,X)/np.linalg.norm(r)/np.linalg.norm(ols(ztest,X)),
       'scaled_if_repeatable':delta/gain,'scaled_hi':hi/gain}
    for b in [0,.05,.1,.25,.5,1]:
        for m,w in [('raw',s),('centered',centered)]:
            f[f'passed_{m}_{b}']=planted(W,T,w,b*gain)
    return f,s

def compare(g,tr,folder,out):
    count=pd.read_csv(folder/'GSE230546_S22186_read_counts.txt.gz',index_col=0,sep='\t',na_filter=False)
    count=count[~count.index.duplicated(keep=False)]
    assert count.shape[1]==6
    base=['expression','length']
    a=base+['stage']
    b=a+['injury_ad_injured','injury_if_injured','day14_DN']
    c=b+['ar45_disease']
    v=g.dropna(subset=c+['KO','treatment'])
    assert len(v)==11776
    log=norm(count).loc[v.symbol].values
    results=[]; scores=[]
    for i,keys in enumerate([base,a,b,c,c+['bmp_disease']]):
        subset=v.dropna(subset=keys)
        z=subset.KO.values
        f,s=score_fit(subset,tr,keys,z,z)
        results.append(dict(model=i,form='full',excluded_control=-1,excluded_mutant=-1,**f))
        scores.extend(dict(model=i,library=t,group='D' if j<3 else 'T',centered_score=w) for j,(t,w) in enumerate(zip(tr,s)))
        if i==4: continue
        for j,k in it.product(range(3),range(3,6)):
            p=log[:,[ii for ii in range(3,6) if ii!=k]].mean(1)
            q=log[:,[ii for ii in range(3) if ii!=j]].mean(1)
            ztrain=p-q; ztest=log[:,k]-log[:,j]
            f,s=score_fit(v,tr,keys,ztrain,ztest)
            results.append(dict(model=i,form='split',excluded_control=j+45,excluded_mutant=k+45,**f))
    z=pd.DataFrame(results)
    z.to_csv(out/'conditional.csv',index=False,float_format='%.10g')
    pd.DataFrame(scores).to_csv(out/'coefficients.csv',index=False,float_format='%.10g')
    print(z[z.form.eq('full')].round(4).to_string(index=False))
    print(z[z.model.eq(3)&z.form.eq('split')].round(4).to_string(index=False))
