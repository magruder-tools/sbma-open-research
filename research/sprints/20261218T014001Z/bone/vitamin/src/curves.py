"""B09b. Measure how much a 3.15 kg contrast depends on modeling decisions.
Pass the same arguments as fat.py. Exploratory aggregate analyses.
"""
from fat import cov,supp,activity,design_cov
from sample import load,save
import pandas as pd,numpy as np
from scipy.stats import t

lo,hi=18.17,21.32
def basis(fat,alst,model):
    f=(fat-20)/10
    if model=='linear':return {'linear':f}
    if model=='spline':return {'linear':f,**{'k'+str(k):np.maximum(0,(fat-k)/10) for k in (15,25,35)}}
    if model=='log':return {'logfat':np.log(fat/20)}
    if model=='interaction':return {'linear':f,'square':f*f,'by_lean':f*(alst-24)/5}
    raise ValueError()
def models(data,grid,split,use,shape,controls,weighted):
    cols=[v for v in cov if v!='fat' and (v!='season' or controls!='no_half_year')]
    if controls in ('supplements','activity'):cols+=supp
    if controls=='activity':cols+=activity
    q=data[data.category==6] if use=='subset' else data
    q=q.dropna(subset=cols+['fat','vitD'])
    a=pd.get_dummies(q[['category','cycle']].astype(str),drop_first=True,dtype=float)
    a['constant']=1.
    a[cols]=q[cols]
    names=basis(q.fat,q.alst,shape)
    for k,v in names.items():
        a[k]=v
        if use=='diff':a['diff_'+k]=v*(q.category==6)
    # A zero column at an outer knot has zero contrast over 18.17 to 21.32.
    inactive=list(a.columns[(a==0.).all()])
    assert set(inactive)<=set(['k35','diff_k35'])
    X=a.drop(columns=inactive).to_numpy()
    y=q.vitD.to_numpy()
    w=q.weight.to_numpy() if weighted else np.ones(len(q))
    w=w/w.sum()
    assert len(q)>100 and np.linalg.matrix_rank(X)==X.shape[1], (use,split,controls,shape,len(q),a.columns[(a.max()-a.min())==0])
    G=np.linalg.inv(X.T @ (w[:,None]*X))
    B=G @ X.T @ (w*y)
    assert np.allclose(B,np.linalg.lstsq(X*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0],atol=1e-7,rtol=1e-8)
    influence=(w*(y-X @ B))[:,None]*X @ G.T
    var,df=design_cov(q,grid[grid.cycle.isin(q.cycle.unique())],influence)
    for L in [16.21,24.] if shape=='interaction' else [24.]:
        b1=basis(lo,L,shape)
        b2=basis(hi,L,shape)
        d={('diff_' if use=='diff' else '')+k:b2[k]-b1[k] for k in b1}
        h=np.array([d.get(v,0.) for v in a.columns if v not in inactive])
        v=w*(X @ (G @ h))
        b=B @ h
        assert abs(v.sum())<1e-7 and abs(v @ y-b)<1e-7
        se=(h @ var @ h)**.5
        delta=t.ppf(.975,df)*se
        # Relative dispersion of the contrast weights, not a number of participants.
        concentration=(np.abs(v).sum())**2/(v @ v)
        yield dict(sample=use,cycles=split,basis=shape,lean=L if shape=='interaction' else '',
                   adjust=controls,weighted=weighted,n=len(q),df=df,ng_ml=b,SE=se,lo=b-delta,hi=b+delta,
                   p_two_sided=2*t.sf(abs(b)/se,df),weight_dispersion=concentration)
def main():
    x,g=load()
    rows=[]
    for split in ['GHIJ','GH','IJ']:
        for use in ['pooled','subset','diff']:
            for controls in ['no_half_year','base','supplements','activity']:
                for shape in ['linear','log','spline','interaction']:
                    for weight in [False,True]:
                        rows+=list(models(x[x.cycle.isin(list(split))],g,split,use,shape,controls,weight))
    save('curves',rows)
    b=pd.DataFrame(rows)
    for s,est in [('pooled',-.7250501949),('subset',-1.616950512)]:
        sub=b[(b.cycles=='GHIJ')&(b['sample']==s)&(b.basis=='linear')&~b.weighted&(b.adjust=='base')]
        assert len(sub)==1 and abs(sub.ng_ml.iloc[0]-est)<1e-7
if __name__=='__main__':main()
