"""P62f. Exact extremal Spearman correlations for a partially ordered
response and a fixed predictor. Continuous completions; ties in measured
responses can be broken in either direction to give outer bounds.
"""
from audit import *


def endpoint(x,y,high,below):
    from scipy.stats import rankdata
    n=len(x)
    u=rankdata(x)-(n+1)/2
    if not high:u=-u
    scale=np.sqrt((u**2).sum()*(n**3-n)/12)
    mask=np.isfinite(y)
    a=u[mask][np.lexsort((u[mask],y[mask]))]
    b=np.sort(u[~mask])
    # The missing values must be ordered by their predictor ranks at the
    # maximizing assignment (exchange argument). Merge the two sequences.
    score=np.full((len(a)+1,len(b)+1),-np.inf)
    score[0,0]=0.
    for j in range(len(a)+1):
        for k in range(len(b)+1):
            if j and (not below or k==len(b)):
                score[j,k]=max(score[j,k],score[j-1,k]+(j+k)*a[j-1])
            if k:
                score[j,k]=max(score[j,k],score[j,k-1]+(j+k)*b[k-1])
    return score[-1,-1]/scale*(1 if high else -1)


def selftest():
    from itertools import permutations
    from scipy.stats import rankdata
    rng=np.random.default_rng(1801)
    for n in range(4,8):
        for missing in range(n-1):
            x=rng.integers(1,10,n)
            if len(np.unique(x))<2:continue
            y=rng.permutation(n).astype(float)
            y[:missing]=np.nan
            v=np.array(list(permutations(range(n))))
            v=v[(np.argsort(v[:,missing:],axis=1)==np.argsort(y[missing:])).all(axis=1)]
            for below in [False,True]:
                t=v[(v[:,:missing]<missing).all(axis=1)] if below else v
                u=rankdata(x)-(n+1)/2
                test=(t @ u)/np.sqrt((u**2).sum()*(n**3-n)/12)
                assert np.isclose(endpoint(x,y,False,below),min(test))
                assert np.isclose(endpoint(x,y,True,below),max(test))


def run(d,out):
    c=pd.read_csv(d/'raw_proteomics.csv',index_col=0)
    b=pd.read_csv(d/'metadata_proteomics.csv').set_index('fiberID')
    ix=c.columns.intersection(b.index)
    m=c.loc[c.index.notna()&~c.index.duplicated(False),ix]
    bg=m.loc[m.notna().mean(axis=1)>=.70].median()
    fast=m.loc['MYH1']+m.loc['MYH2']
    x=m.loc['MYH1']/fast; v=fast/(fast+m.loc['MYH7'])
    rows=[]
    for method,y in [('raw',m.loc['PLN']),('normalized',m.loc['PLN']/bg)]:
        for cut in [.6,.8,.9]:
            sub=(v>=cut)&x.notna()
            for below in [False,True]:
                lo=[];high=[];ties=0
                for _,ids in b.loc[ix[sub]].groupby('subject').groups.items():
                    a,z=x[ids].values,y[ids].values
                    ties+=len(z[np.isfinite(z)])-len(set(z[np.isfinite(z)]))
                    lo.append(endpoint(a,z,False,below))
                    high.append(endpoint(a,z,True,below))
                rows.append([method,cut,below,len(lo),sum(sub),y[sub].isna().sum(),ties,
                             np.mean(lo),np.mean(high),sum(t<0 for t in high)])
    f='scale cut missingLow people eligible missing ties mean_lower mean_upper mustBeNegative'
    pd.DataFrame(rows,columns=f.split()).to_csv(out/'missing.csv',index=False,float_format='%.10g')


if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3]);check(d,REPO)
    selftest()
    run(d,out)
