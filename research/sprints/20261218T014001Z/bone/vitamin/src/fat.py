"""B09a. Reference slopes and sensitivities. Run with sample.py and inputs.tsv."""
from sample import load,save
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.spatial import ConvexHull
cov=['age','height','season','alst','fat']
supp=['ln_ten','no_D_amount']
activity=['PAQ605','PAQ620','PAQ635','PAQ650','PAQ665','sit_h']
def design_cov(x,grid,inf):
    keys=['cycle','SDMVSTRA','SDMVPSU']
    z=x[keys].reset_index(drop=True).copy()
    cols=['e'+str(i) for i in range(inf.shape[1])]
    z[cols]=inf
    g=grid.merge(z.groupby(keys,as_index=False)[cols].sum(),on=keys,how='left',validate='one_to_one').fillna(0)
    var=np.zeros((len(cols),len(cols)));df=0
    for _,b in g.groupby(keys[:2]):
        n=len(b)
        u=b[cols].to_numpy()
        v=u-u.mean(axis=0)
        assert n>=2
        df+=n-1
        var+=n/(n-1)*v.T @ v
    return var,df
def fit(x,grid,tag,cols,weighted):
    q=x.dropna(subset=cols).copy()
    assert len(q)>80
    a=pd.get_dummies(q[['category','cycle']].astype(str),drop_first=True,dtype=float)
    a['constant']=1.
    a[cols]=q[cols]
    X=a.to_numpy()
    assert np.linalg.matrix_rank(X)==X.shape[1]
    y=q.vitD.to_numpy()
    w=q.weight.to_numpy()/len(q.cycle.unique()) if weighted else np.ones(len(q))
    w=w/w.sum()
    G=np.linalg.inv(X.T @ (w[:,None]*X))
    B=G @ X.T @ (w*y)
    ref=np.linalg.lstsq(X*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0]
    assert np.allclose(ref,B,atol=1e-7,rtol=1e-8)
    e=y-X @ B
    influence=(w*e)[:,None]*X @ G.T
    assert abs(influence.sum(axis=0)).max()<1e-7
    var,df=design_cov(q,grid[grid.cycle.isin(q.cycle.unique())],influence)
    r=[]
    comps={'fat_3.15kg':dict(fat=3.15),'fat_10kg':dict(fat=10.)}
    if 'alst' in cols:
        comps['Japanese_profile']=dict(fat=3.15,alst=-.68,age=1.7,height=-.2)
        comps['lean_minus_.68']=dict(alst=-.68)
    if 'season' in cols:comps['exam_half_year']=dict(season=1.)
    if 'ln_ten' in cols:comps['supp_0_to_10ug']=dict(ln_ten=np.log(2))
    for k,d in comps.items():
        h=np.array([d.get(v,0.) for v in a.columns])
        b=B @ h
        se=np.sqrt(h @ var @ h)
        half=t.ppf(.975,df)*se
        r.append(dict(analysis=tag,weighted=weighted,n=len(q),df=df,contrast=k,ng_ml=b,se=se,lo=b-half,hi=b+half,
                fraction_of_2_6=-b/2.6 if k in ['Japanese_profile','fat_3.15kg'] else ''))
    return r
def support(x):
    # Proximity as specified for B08b. Suppress counts below 10.
    A=x[['age','height','alst','fat']].to_numpy()
    v=ConvexHull(A).equations
    r=[]
    for k,p in [('prior_fracture',[55.2,169.3,15.87,21.32]),('no_fracture',[53.5,169.5,16.55,18.17])]:
        count=(abs(A-p)<=[5,5,2,5]).all(1).sum()
        smi=p[2]/(p[1]/100)**2
        r.append(dict(group=k,n=len(x),nearby=count if count>=10 else '<10',
                 hull=bool((v[:,:4] @ p+v[:,4]<=1e-8).all()),ratio_from_means=smi,
                 reference_smi_05=x.smi.quantile(.05),reference_fat_05=x.fat.quantile(.05),
                 reference_fat_median=x.fat.median(),reference_D_mean=x.vitD.mean(),
                 reference_D_sd=x.vitD.std(),reference_D_low=(x.vitD<20).mean()))
    return r
def main():
    x,g=load()
    tests=[('primary',x,cov),('no_alst',x,[v for v in cov if v!='alst']),
           ('supplement',x,cov+supp),('plus_activity',x,cov+supp+activity),
           ('no_supplements',x[x.no_supplements],cov),('Asian_category',x[x.category==6],cov)]
    for h in ['GH','IJ','G','H','I','J']:
        tests.append((h,x[x.cycle.isin(list(h))],cov))
    allrows=[]
    for tag,data,cols in tests:
        for weighted in [False,True]:
            allrows+=fit(data,g,tag,cols,weighted)
    save('slopes',allrows)
    save('support',support(x))
if __name__=='__main__':main()
