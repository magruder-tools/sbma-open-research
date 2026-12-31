"""Post hoc checks of two missing FVC endpoints, group trajectories and estimation error."""
import sys
from pathlib import Path
import numpy as np
from scipy.stats import ttest_ind
from read_panels import extract,HERE
from align import both
from check import table,r

def extend(p):
    z,=both(p,5)
    # Exact complements by coordinate, group and outcome in each panel.
    other=[]
    for k,w in enumerate(p):
        subset=z[:,[k,4+int(k>=2),6]]
        left=[row for row in w if not (row==subset).all(axis=1).any()]
        assert len(left)==1 and left[0][2]==1
        other.append(left[0])
    A,B,C,D=other
    assert A[1]==B[1] and C[1]==D[1]
    pre=[A[0],B[0],B[0],B[0]-A[0],A[1],np.nan,1.]
    post=[C[0]-D[0],C[0],C[0],D[0],np.nan,C[1],1.]
    # For two extra cases, an unplotted biochemical measure is obtained by subtraction.
    return np.vstack([z,pre,post])

def anchors(w,out):
    a,b,c,d,x,y,g=w.T
    m=(b+c)/2
    rows=[]
    for h,name,target in [(-1,'slow',[213.9,479.7,635.6,259.3,435.7,711.5,5.5,39.6]),
                          (1,'fast',[300.5,430.3,690.4,229.8,360.7,517.,-23.8,23.2])]:
        mask=g==h
        delta=100*d[mask]/a[mask]
        stats=[*np.percentile(a[mask],[0,50,100]),*np.percentile(m[mask],[0,50,100]),np.mean(delta),np.std(delta,ddof=1)]
        for k,old,new in zip(('initial_min','initial_median','initial_max','final_min','final_median','final_max','percent_mean','percent_sd'),target,stats):
            rows.append(dict(group=name,summary=k,paper=old,estimated=new,difference=new-old))
    table(out,'table2_checks',rows)
    rows=[]
    for name,val in [('absolute_ng_ml',d),('percent',100*d/a),('log_ratio',np.log1p(d/a)),
                     ('starting_ng_ml',a),('final_ng_ml',m)]:
        fast=val[g>0];slow=val[g<0]
        fit=ttest_ind(fast,slow,equal_var=False)
        lo,hi=fit.confidence_interval()
        leave=[ttest_ind(np.delete(fast,k),slow,equal_var=False).pvalue for k in range(len(fast))]
        leave.extend(ttest_ind(fast,np.delete(slow,k),equal_var=False).pvalue for k in range(len(slow)))
        rows.append(dict(quantity=name,fast_mean=fast.mean(),slow_mean=slow.mean(),
            fast_minus_slow=fast.mean()-slow.mean(),welch_low=lo,welch_high=hi,welch_p=fit.pvalue,
            omit_one_p_min=min(leave),omit_one_p_max=max(leave),omissions_p_ge_05=sum(p>=.05 for p in leave)))
    table(out,'group_changes',rows)

def batch(u,v,*adj):
    # Row-wise centered correlation of residuals after adjustment.
    u,v,*design=np.broadcast_arrays(u,v,*adj)
    u,v,*design=[q-q.mean(axis=-1,keepdims=True) for q in (u,v,*design)]
    for k,z in enumerate(design):
        q=z/np.linalg.norm(z,axis=-1,keepdims=True)
        def res(x):return x-(q*x).sum(axis=-1,keepdims=True)*q
        u,v=res(u),res(v)
        for j in range(k+1,len(design)):design[j]=res(design[j])
    return (u*v).sum(axis=-1)/(np.linalg.norm(u,axis=-1)*np.linalg.norm(v,axis=-1))

def miss(w,out):
    a,b,c,d,x,y,g=w.T
    rows=[]
    for cap in [5,10,20,30,50,None]:
        if cap is None:
            xx=np.arange(np.nanmin(x),np.nanmax(x)+1)
            yy=np.arange(np.nanmin(y),np.nanmax(y)+1)
            label='visit_ranges'
        else:
            xx=np.arange(max(0,y[-1]-cap),y[-1]+cap+1)
            yy=np.arange(max(0,x[-2]-cap),x[-2]+cap+1)
            label='absolute_change_at_most_'+str(cap)
        X=np.tile(x,(len(xx)*len(yy),1))
        Y=np.tile(y,(len(xx)*len(yy),1))
        X[:,-1]=np.repeat(xx,len(yy))
        Y[:,-2]=np.tile(yy,len(xx))
        for name,args in [('dS_dF',(d,Y-X)),('S0_dF',(a,Y-X)),('dS_F1_given_F0_S0',(d,Y,X,a)),
                         ('S0_F1_given_F0',(a,Y,X))]:
            v=batch(*args)
            assert np.isfinite(v).all()
            for j in [0,len(X)//2,len(X)-1,int(np.argmax(v)),int(np.argmin(v))]:
                assert abs(v[j]-r(*[z if z.ndim==1 else z[j] for z in args]))<1e-9
            rows.append(dict(rule=label,variable=name,completions=len(v),minimum=v.min(),maximum=v.max()))
    table(out,'missing',rows)

def errors(w,out):
    a,b,c,d,x,y,g=w.T
    rows=[]
    for label,cols in [('F0',[x]),('F0_S0',[x,a]),('F0_S1',[x,c]),('F0_dS',[x,d]),('F0_S0_dS',[x,a,d]),('F0_S0_S1',[x,a,c])]:
        X=np.column_stack([np.ones(len(x)),*cols])
        pred=[]
        for j in range(len(x)):
            keep=np.arange(len(x))!=j
            pred.append(X[j] @ np.linalg.lstsq(X[keep],y[keep],rcond=None)[0])
        e=np.array(pred)-y
        if label=='F0':base=e
        rows.append(dict(predictors=label,n=len(e),mae=np.mean(abs(e)),median_ae=np.median(abs(e)),
                         rmse=np.mean(e**2)**.5,closer_than_F0=(abs(e)<abs(base)).sum(),
                         sum_squared_error_relative_to_F0=np.sum(e**2)/np.sum(base**2)))
    table(out,'estimate',rows)

if __name__=='__main__':
    assert __debug__
    folder=sys.argv[1]
    out=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    w=extend(extract(folder))
    anchors(w,out)
    miss(w,out)
    errors(w[:-2],out)
    print('Checked S1P summaries, missing outcomes and held-out estimates.')
