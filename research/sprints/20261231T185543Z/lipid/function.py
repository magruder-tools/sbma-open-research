"""Secondary checks from Fig. 4, Fig. 5A/B and Supplementary Fig. 3A/B."""
from pathlib import Path
import sys
import numpy as np
from read_panels import HERE,X_TICKS
from walking import load,model
from check import table,describe
from scipy.optimize import linear_sum_assignment
from scipy.ndimage import map_coordinates
from scipy.signal import fftconvolve
from scipy.stats import spearmanr, ttest_ind
from check import r
# ALSFRS-R score counts per color in Supplementary 3A and Fig 5A.
# Cross-checked against Table 1 and previous clinical reconstruction.
M=[[[38,39,39,40,40,40,41,42,43,43,43,45],[34,34,36,37,38,40,40,40,45]],
   [[36,37,37,38,39,39,40,40,40,42,43,44],[24,27,29,29,33,35,35,36,41]]]

def scores(im,j,lipid,sign,marker,threshold=45):
    if marker=='A':
        xx=[[196.21,270.64,345.04,419.5,493.96,568.37],[727.21,801,874.49,948,1021.8,1095.29],X_TICKS[2],X_TICKS[3]][j]
        yy=[[71.49,127.42,183,239.09,294.84,350.11,406],[74.44,129.12,184,238.98,293.72,348.95,403.5],
            [87,166.98,246.63,326.07,405.74],[87.39,167.93,248.32,328.94,409]][j]
        ytick=np.arange(len(yy))*(-2 if j<2 else -5)+(46 if j<2 else 45)
        ylo,yhi=65,455
    else:
        xx=[[218.16,288.71,359.21,430,500.51,570.89],[749.92,820,889.27,959.32,1028.91,1098.6],
            [222.92,296.27,369.09,442.47,515.49,588.58],[771.72,835.5,899.1,963.35,1027.1,1090.84,1154.91,1218.52]][j]
        yy=[[635.34,681.49,728,773.43,820,865.62,911.55,957.88],[639,684.1,729.27,774.78,820,865.17,910.33,955.56],
            [646.59,710,773.95,837.36,900.87,964.49,1027.9],[646.56,710.73,775.07,839.1,903.25,967.46,1031.57]][j]
        ytick=np.arange(len(yy))*(-250)+(1750 if j<2 else 1500)
        ylo,yhi=570,1050
    points=np.polyval(np.polyfit(np.arange(len(xx))*100+(-400 if j==3 else 200),xx,1),lipid)
    crop=im[ylo:yhi].astype(float)
    color=(crop[:,:,0]-crop[:,:,2])*sign
    axis=np.arange(-11,12)
    dist=np.hypot(axis[:,None],axis[None,:])
    rad=8.1 if j<2 else 8.7
    wt=np.where(dist<=rad,1,np.where(dist<rad+2.5,-.65,0))
    near=fftconvolve((color>threshold).astype(float),wt,mode='same')/(wt==1).sum()
    if marker=='A':
        values=np.array(M[j//2][(sign+1)//2])
    else:
        values=np.arange(1,1781)
    ypix=np.polyval(np.polyfit(ytick,yy,1),values)-ylo
    coords=np.array(np.meshgrid(ypix,points,indexing='xy'))
    match=map_coordinates(near,coords,order=1,mode='constant')
    return values,match

def measure(im,a,b,g,letter,thr=45):
    out=[]
    for j in [0,2]:
        full=[]
        for sign in [-1,1]:
            sel=g==sign
            val,p=scores(im[j//2],j,(a if j==0 else b)[sel],sign,letter,thr)
            _,q=scores(im[j//2],j+1,(b if j==0 else b-a)[sel],sign,letter,thr)
            if letter=='A':
                # Use each element in the observed multiset exactly once.
                row,col=linear_sum_assignment(-p-q)
            else:
                row=np.arange(len(p))
                col=np.argmax(p+q,axis=1)
            full.extend(val[col])
        out.append(np.array(full))
    return out

def panel_checks(a,b,g,x,y,letter):
    reported={'A':[-.116,.291,.317,.316],'B':[-.096,-.565,-.451,-.255]}
    groupmeans={'A':[[41.08,38.22],[39.58,32.11]],'B':[[655.67,863.56],[423.08,593.00]]}
    groupstd={'A':[[2.11,3.49],[2.47,5.28]],'B':[[328.91,513.57],[186.83,382.40]]}
    rows=[]
    for j,(s,v) in enumerate(zip([a,b,b,b-a],[x,x,y,y])):
        rank=(j>=2 and letter=='B')
        estimate=spearmanr(s,v).statistic if rank else r(s,v)
        rho=reported[letter][j]
        assert abs(estimate-rho)<(.007 if rank else .003)
        for k,sign in enumerate([-1,1]):
            subset=v[g==sign]
            m=groupmeans[letter][j//2][k]
            sd=groupstd[letter][j//2][k]
            tol=.006 if letter=='A' else 1.5
            assert abs(subset.mean()-m)<tol and abs(subset.std(ddof=1)-sd)<tol
            rows.append(dict(panel=['S3_left','S3_right','5_left','5_right'][j],outcome=letter,
                method='rank' if rank else 'Pearson',plotted=rho,estimate=estimate,group='fast' if sign==1 else 'slow',
                mean_paper=m,mean_read=subset.mean(),sd_paper=sd,sd_read=subset.std(ddof=1)))
    return rows

def cut(a,b,x,y):
    rows=[]
    for k in [1,2,3,4,5]:
        sel=x-y>k
        assert min(sel.sum(),(~sel).sum())>=3
        for name,v in [('ng_ml',b-a),('percent',100*(b/a-1))]:
            fit=ttest_ind(v[sel],v[~sel],equal_var=False)
            lo,hi=fit.confidence_interval()
            rows.append(dict(decline_greater_than=k,fast_n=sel.sum(),slow_n=(~sel).sum(),
                             unit=name,fast_mean=v[sel].mean(),slow_mean=v[~sel].mean(),
                             difference=v[sel].mean()-v[~sel].mean(),low=lo,high=hi,p=fit.pvalue))
    return rows

def run(folder,out):
    im,a,b,g=load(folder)
    d=b-a
    panels=[];stats=[];algorithm=[]
    for letter,var in [('A','ALSFRSR'),('B','CK')]:
        x,y=measure(im,a,b,g,letter)
        panels.extend(panel_checks(a,b,g,x,y,letter))
        if letter=='A':
            assert np.array_equal((x-y)>3,g==1)
            table(out,'cutoffs',cut(a,b,x,y))
            table(out,'score_adjustment',[model(b,g,x,g!=0,extra) for extra in (None,a)])
        for label,u,v,adj in [
                ('S0_change',a,y-x,[]),('dS_change',d,y-x,[]),
                ('pctS_change',100*d/a,y-x,[]),
                ('dS_initial',d,x,[]),('dS_final',d,y,[]),
                ('dS_final_given_initial',d,y,[x]),
                ('dS_final_given_both_initial',d,y,[x,a])]:
            stats.append(describe(var+'_'+label,u,v,*adj))
        for t in [30,40,45,50,60,70]:
            i,j=measure(im,a,b,g,letter,t) if t!=45 else (x,y)
            algorithm.append(dict(outcome=var,chroma_threshold=t,max_initial_difference=max(abs(x-i)),
                                  max_final_difference=max(abs(y-j)),dS_change=r(d,j-i),
                                  dS_given_both_initial=r(d,j,i,a),S0_change=r(a,j-i)))
    table(out,'function_checks',panels)
    table(out,'function_associations',stats)
    table(out,'function_sensitivity',algorithm)

if __name__=='__main__':
    assert __debug__
    run(sys.argv[1], Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
