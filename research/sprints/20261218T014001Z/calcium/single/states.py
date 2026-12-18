"""P62c. Opposite marker directions by reweighting healthy human RNA profiles.
All weights refer only to the contribution to selected transcripts, not to
physical tissue fractions or counts of people or cells.
"""
from typed import *
from scipy.optimize import linprog
from scipy.stats import spearmanr


def upper(x,y,cap=1.,fraction=1.,slow=False):
    """Maximize SLN fold with constraint pump fold <= fraction.
    Charnes-Cooper transformation scales both simplex vectors by baseline SLN.
    First coordinate is slow. No extra fraction moved beyond cap.
    """
    n=len(x); x=x/x.max();y=y/y.max()
    assert min(x)>0 and min(y)>0
    one=np.ones(n);zero=np.zeros(n)
    obj=np.r_[zero,-x]
    eq=[np.r_[x,zero],np.r_[one,-one]]
    mat=[np.r_[-fraction*y,y]]
    if slow:mat.append(np.r_[np.eye(n)[0],-np.eye(n)[0]])
    if cap<1:
        # TV = maximum positive difference on any subset
        for k in range(1,n):
            for subset in combinations(range(n),k):
                mask=np.zeros(n);mask[list(subset)]=1
                mat.append(np.r_[-mask-cap,mask])
    fit=linprog(obj,A_ub=np.array(mat),b_ub=np.zeros(len(mat)),A_eq=eq,b_eq=[1.,0.],
                bounds=(0,None),method='highs')
    if fit.status==2:return np.nan
    assert fit.success
    a,b=np.split(fit.x,2)
    a=a/a.sum();b=b/b.sum()
    assert abs((x @ b)/(x @ a)+fit.fun)<1.e-6
    assert y @ b<=fraction*(y @ a)+1.e-7
    assert .5*abs(b-a).sum()<=cap+1.e-7
    return -fit.fun


def edges(x,y,ratio):
    # At most three nonzero weights at a vertex with two simplex equalities
    # and one pump inequality. Check every pure pair and single mixed edge.
    n=len(x);tot=[]
    for j in range(n):
        for i in range(n):
            if y[i]<=ratio*y[j]+1.e-9:tot.append(x[i]/x[j])
        for i,k in combinations(range(n),2):
            if y[i]==y[k]:continue
            a=(ratio*y[j]-y[i])/(y[k]-y[i])
            if 0<=a<=1:tot.append((x[i]+a*(x[k]-x[i]))/x[j])
            a=(y[j]/ratio-y[i])/(y[k]-y[i])
            if 0<=a<=1:tot.append(x[j]/(x[i]+a*(x[k]-x[i])))
    return max(tot,default=np.nan)


def bound(r,a,out):
    records=[]
    for floor in [.6,.8,.9]:
        lab=labels(r,SUBSETS['MYH'],floor)
        for extra in [False,True]:
            groups=['MYH7','MYH2','MYH1']+(['other']if extra else [])
            for minimum in [1,3]:
                profiles=[]
                for _,idx in a.groupby('subject').groups.items():
                    v=lab.loc[idx]
                    if (v.value_counts().reindex(groups,fill_value=0)<minimum).any():continue
                    z=r[idx].T.groupby(v).sum().T[groups]
                    x=(1e6*z/z.sum()).loc[['SLN','ATP2A1','ATP2A2','CANX']].values
                    profiles.append(x)
                # First summarize each profile at the person level. Then test
                # the pooled reference formed by averaging people equally.
                for cap,slow,ratio in [(1.,False,q) for q in [1.,.9,.8,.7,.5,.287]]+[
                                     (.10,False,1.),(.20,False,1.),(.40,False,1.),
                                     (.20,True,.9),(.20,True,.8),(.20,True,.7)]:
                    vals=[]
                    for m in profiles+[np.mean(profiles,axis=0)]:
                        x,y=m[:2]
                        u=upper(x,y,cap,ratio,slow)
                        if cap==1. and not slow:
                            assert np.isclose(edges(x,y,ratio),u,equal_nan=True)
                        vals.append(u)
                    pool=vals.pop()
                    v=np.array(vals)
                    ok=v[np.isfinite(v)]
                    records.append([floor,minimum,extra,cap,slow,ratio,len(v),len(ok),sum(ok>1+1.e-7),
                            np.min(ok) if len(ok) else np.nan,np.median(ok) if len(ok) else np.nan,
                            np.max(ok) if len(ok) else np.nan,pool])
    pd.DataFrame(records,columns=('cutoff minimum other cap keepSlow maxPump n feasible canRise '
              'lowest median highest pooled').split()).to_csv(out/'limits.csv',index=False,float_format='%.10g')


def trend(values,meta,assay,out):
    # Select fast on MYHs alone. Within fast compare MYH1 share in those
    # two isoforms, continuously and comparing upper vs lower thirds.
    z=measures(1e6*values/values.sum(),'RNA') if assay=='RNA' else measures(np.log2(values),'protein')
    z=z.loc[z.index.intersection(['SLN','ATP2A1','ATP2A2','CANX','PLN','SLN/ATP2A1','ATP2A1/CANX','SLN/sum'])]
    fast=values.loc['MYH1']+values.loc['MYH2']
    fraction=fast/(fast+values.loc['MYH7'])
    xf=values.loc['MYH1']/fast
    output=[]
    for cut in [.6,.8,.9]:
        for g in z.index:
            between=[];within=[];nf=0
            for _,idx in meta.groupby('subject').groups.items():
                cur=pd.DataFrame(dict(frac=xf,y=z.loc[g],fast=fraction)).loc[idx].dropna()
                cur=cur[cur.fast>=cut]
                if len(cur)<6 or cur.frac.nunique()<3 or cur.y.nunique()<2:continue
                k=len(cur)//3
                u=cur.sort_values('frac')
                within.append(spearmanr(u.frac,u.y).statistic)
                between.append(u.y.iloc[-k:].mean()-u.y.iloc[:k].mean())
                nf+=len(cur)
            for method,data in [('rho',within),('upper_minus_lower',between)]:
                output.append([cut,g,nf,method,*desc(np.asarray(data))])
    col='fastCut marker fibers summary '+FIELDS
    pd.DataFrame(output,columns=col.split()).to_csv(out/(assay+'_gradient.csv'),index=False,float_format='%.10g')


if __name__=='__main__':
    d,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
    check(d,FILES)
    (r,a),(p,b)=pairs(d)
    bound(r,a,out)
    trend(r,a,'RNA',out)
    trend(2**p,b,'protein',out)
