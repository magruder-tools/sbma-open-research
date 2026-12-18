"""X06 and X07. Aggregate repeated measurements by mouse in Prakasam et al. Fig. 8.
Only reads mouse sheets from the externally obtained source ZIP. No microdata output.
"""
import sys, hashlib, io, math
from pathlib import Path
from zipfile import ZipFile
from itertools import combinations
from functools import lru_cache
import openpyxl
import numpy as np
import pandas as pd
from scipy import stats

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC9902531.1/41467_2023_36186_MOESM6_ESM.zip"
HASH = "c2ec0231550a7b83416de40e3657bcef3e7e66f0ecfabd8191e6eed3d7675e63"
def load(path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==HASH
    with ZipFile(path) as archive:
        def sheet(prefix,name):
            k,=[k for k in archive.namelist() if k.startswith(prefix) and k.endswith('.xlsx')]
            wb=openpyxl.load_workbook(io.BytesIO(archive.read(k)),data_only=True,read_only=True)
            return list(wb[name].values)
        r=sheet('source data','FIGURE 8')
        s=sheet('SUMMARY','FIG 8')
    assert '134' in s[1][2] and '133' in s[7][2]
    tabs={}
    for endpoint,j in zip(['wire','rotarod','weight'],[1,7,14]):
        assert r[2][j:j+3]==('ID','Group','Week')
        vals=[a[j:j+4] for a in r[3:156] if a[j] is not None]
        df=pd.DataFrame(vals,columns=['mouse','group','week','y'])
        assert set(df.group)=={'TgAR100Q - miRNA PRMT6 and LSD1','TgAR100Q - saline solution'}
        assert (df.y=='N/A').sum()==int(endpoint=='weight')
        df['y']=pd.to_numeric(df.y.mask(df.y=='N/A'))
        df['arm']=df.group.str.contains('miRNA').astype(int)
        d=df.pivot(index=['arm','mouse'],columns='week',values='y').sort_index(ascending=[False,True])
        assert (d.index.get_level_values(0)==[1]*8+[0]*9).all() and list(d.columns)==list(range(5,14))
        if tabs: assert d.index.equals(tabs['wire'].index)
        tabs[endpoint]=d
    assert [np.isfinite(d.to_numpy()).sum() for d in tabs.values()]==[152,151,152]
    return tabs,r

@lru_cache(None)
def assign(n,k):
    ids=np.array(list(combinations(range(n),k)))
    v=np.zeros((len(ids),n))
    v[np.arange(len(ids))[:,None],ids]=1.
    return v

def exact(x,k):
    x=np.array(x,dtype=float)
    n=len(x)
    a,b=x[:k],x[k:]
    signs=assign(n,k)
    diffs=(signs/k-(1-signs)/(n-k)) @ x
    diffs[np.abs(diffs)<1e-11]=0
    def twosided(d):
        return np.mean(np.abs(d)>=abs(d[0])-1e-9)
    # Rank statistic with tied scores averaged. All allocation ties included.
    rd=(signs/k-(1-signs)/(n-k)) @ stats.rankdata(x)
    s1=a.var(ddof=1)/k
    s2=b.var(ddof=1)/(n-k)
    if s1+s2>0:
        se=math.sqrt(s1+s2)
        df=(s1+s2)**2/(s1**2/(k-1)+s2**2/(n-k-1))
        ci=stats.t.ppf(0.975,df)*se
        p=2*stats.t.sf(abs(diffs[0])/se,df)
    else:
        ci=p=np.nan
    jack=[np.delete(a,i).mean()-b.mean() for i in range(k)]+[a.mean()-np.delete(b,i).mean() for i in range(n-k)]
    return dict(n_T=k,n_C=n-k,mean_T=a.mean(),mean_C=b.mean(),difference=diffs[0],
                sd_T=a.std(ddof=1),sd_C=b.std(ddof=1),min_delete1=min(jack),max_delete1=max(jack),
                allocations=len(diffs),count_extreme=int(np.sum(np.abs(diffs)>=abs(diffs[0])-1e-9)),
                exact_P=twosided(diffs),rank_P=twosided(rd),Welch_P=p,Welch_lo=diffs[0]-ci,Welch_hi=diffs[0]+ci)

def holm(ps):
    i=np.argsort(ps)
    v=np.empty(len(ps))
    v[i]=np.minimum(1,np.maximum.accumulate(np.sort(ps)*np.arange(len(ps),0,-1)))
    return v

def pooled(d):
    # Ordinary independent-row two-way ANOVA with both factors sum-coded,
    # equivalently test equal-weighted contrasts of the 18 cell means.
    x=d.to_numpy()
    cells=np.vstack([np.nanmean(y,axis=0) for y in [x[:8],x[8:]]])
    n=np.vstack([np.isfinite(y).sum(axis=0) for y in [x[:8],x[8:]]])
    resid=x-np.repeat(cells,[8,9],axis=0)
    df=n.sum()-n.size
    mse=np.nansum(resid**2)/df
    def contrast(M):
        v=M @ cells.ravel()
        cov=(M / n.ravel()) @ M.T *mse
        f=v @ np.linalg.solve(cov,v)/len(v)
        return f,stats.f.sf(f,len(v),df)
    diff=np.diff(np.eye(9),axis=0)
    effect=contrast(np.kron([[1,-1]],np.ones((1,9))/9))
    time=contrast(np.kron([[.5,.5]],diff))
    inter=contrast(np.kron([[1,-1]],diff))
    p=2*stats.t.sf(np.abs(cells[0]-cells[1])/np.sqrt(mse*(1/n).sum(0)),df)
    return dict(df=df,MSE=mse,arm_F=effect[0],arm_P=effect[1],time_F=time[0],time_P=time[1],interaction_F=inter[0],interaction_P=inter[1]),p

def weekly(tabs):
    rows=[]; am=[]
    for e,d in tabs.items():
        res,ps=pooled(d)
        am.append(dict(endpoint=e,**res))
        for w,p in zip(d.columns,ps):
            vals=d[w].dropna()
            k=(vals.index.get_level_values(0)==1).sum()
            rows.append(dict(endpoint=e,week=w,pooled_P=p,within_SS=((vals-vals.groupby(level=0).transform('mean'))**2).sum(),**exact(vals.values,k)))
    out=pd.DataFrame(rows)
    out['P_Holm27']=holm(out.exact_P.values)
    out['P_Holm9']=out.groupby('endpoint').exact_P.transform(holm)
    return out,pd.DataFrame(am)

def save(dat,path):
    dat.to_csv(path,index=False,float_format='%.10g')

def windows(tabs,complete):
    """Enumerate a scan of windows, and breakpoints comparing the two sides.
    Reassign entire trajectories, holding missing cells with their subjects.
    Center and standardize against the permutation distribution at each window.
    """
    w=assign(17,8)
    allstats=[]; res=[]
    for label,d in tabs.items():
        if complete:d=d.dropna(axis=1)
        weeks=d.columns
        x=d.to_numpy()
        y=np.nan_to_num(x)
        ok=np.isfinite(x).astype(float)
        m1=(w @ y)/(w @ ok)
        m0=((1-w) @ y)/((1-w) @ ok)
        delta=m1-m0
        for l in range(len(weeks)):
            for h in range(l,len(weeks)):
                res.append(dict(endpoint=label,pattern='mean',start=weeks[l],end=weeks[h]))
                allstats.append(delta[:,l:h+1].mean(1))
            if l<len(weeks)-1:
                res.append(dict(endpoint=label,pattern='later_minus_earlier',start=weeks[l],end=weeks[l+1]))
                allstats.append(delta[:,l+1:].mean(1)-delta[:,:l+1].mean(1))
    values=np.array(allstats).T
    mu=values.mean(0); sigma=values.std(0)
    z=np.abs((values-mu)/np.where(sigma>1e-8,sigma,1.0))
    z[:,sigma<=1e-8]=0
    dat=pd.DataFrame(res)
    dat['contrast']=values[0]
    dat['null_center']=mu
    dat['null_sd']=sigma
    dat['abs_Z']=z[0]
    dat['P_centered']=np.mean(z>=z[0]-1e-9,axis=0)
    def multadj(b):
        return np.mean(b.max(1)[:,None]>=b[0]-1e-9,axis=0)
    dat['P_all_scanned']=multadj(z)
    for key,index in dat.groupby('endpoint').groups.items():
        dat.loc[index,'P_endpoint_scan']=multadj(z[:,index])
    return dat

def challenges(tabs,raw):
    out=[]
    for e,d in tabs.items():
        # Use full data through week 12 for both motor tasks. No pre-treatment time.
        if e=='weight':d=d.drop(columns=12)
        else:d=d.drop(columns=13)
        rr={'all_available_weeks':d.mean(axis=1),'weeks_9_11':d.loc[:,9:11].mean(axis=1),
            'later_vs_5_6':d.loc[:,7:].mean(axis=1)-d[[5,6]].mean(axis=1),
            'later_vs_5_8':d.loc[:,9:].mean(axis=1)-d.loc[:,5:8].mean(axis=1)}
        for lbl,v in rr.items():
            for tag,sel,k in [('all',slice(None),8),('drop_first4_T',slice(4,None),4)]:
                out.append(dict(endpoint=e,summary=lbl,subset=tag,**exact(v.to_numpy()[sel],k)))
    for e,cap in [('wire',60),('rotarod',300)]:
        x=tabs[e][13].to_numpy()
        for tval in [0,cap]:
            for cval in ([0,cap] if e=='rotarod' else [0]):
                v=np.r_[np.nan_to_num(x[:8],nan=tval),np.nan_to_num(x[8:],nan=cval)]
                out.append(dict(endpoint=e,summary='week_13',subset=f'fill_T{tval}_C{cval}',**exact(v,8)))
    # Additional panels are descriptive. Do not attach the qPCR columns to Fig. 8A IDs.
    subres=[]
    for label,j in [('oxidative',None),('Musk',195),('Myog',201),('Ncam',207)]:
        if j:
            ctrl=[a for a in raw[j-1][2:11] if isinstance(a,(int,float))]
            treat=[a for a in raw[j][2:11] if isinstance(a,(int,float))]
            wt=[a for a in raw[j-2][2:11] if isinstance(a,(int,float))]
        else:
            treat=[raw[i][8] for i in range(170,174)]
            ctrl=[raw[i][11] for i in range(170,174)]
            wt=[]
        subres.append(dict(measure=label,reported_F_replay=stats.f_oneway(wt,ctrl,treat).statistic if wt else np.nan,
            equal_var_t=stats.ttest_ind(treat,ctrl).statistic,equal_var_P=stats.ttest_ind(treat,ctrl).pvalue,**exact(treat+ctrl,len(treat))))
    q=pd.DataFrame(subres)
    q['P_Holm4']=holm(q.exact_P.values)
    return pd.DataFrame(out),q

def raw_checks(tabs):
    checks=[]
    for endpoint,d in tabs.items():
        z=d.to_numpy()
        pts=[(9,.008),(10,.081),(11,.045)] if endpoint=='weight' else [(12,.058),(13,.001)] if endpoint=='wire' else [(9,.036),(10,.045),(11,.057)]
        fit,pp=pooled(d)
        df=fit['df']
        for wk,p in pts:
            y=z[:,wk-5]
            a=y[:8][np.isfinite(y[:8])];b=y[8:][np.isfinite(y[8:])]
            def implied(prob):
                return ((a.mean()-b.mean())/stats.t.isf(prob/2,df))**2/(1/len(a)+1/len(b))
            checks.append(dict(endpoint=endpoint,week=wk,printed=p,recomputed=pp[wk-5],
                pool_MSE=fit['MSE'],implied_MSE_low=implied(p-.0005),implied_MSE_high=implied(p+.0005)))
    return pd.DataFrame(checks)

def main():
    src=Path(sys.argv[1])
    out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
    tabs,r=load(src)
    week,pooled_models=weekly(tabs)
    save(week,out/'weeks.csv')
    save(pooled_models,out/'pooled.csv')
    save(windows(tabs,False),out/'scan.csv')
    save(windows(tabs,True),out/'scan_complete.csv')
    c,p=challenges(tabs,r)
    save(c,out/'sensitivity.csv')
    save(p,out/'adjacent.csv')
    save(raw_checks(tabs),out/'caption.csv')

if __name__=='__main__':main()
