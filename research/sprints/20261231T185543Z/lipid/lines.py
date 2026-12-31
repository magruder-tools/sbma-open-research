"""Independent measurement from the dashed segments of Jung et al. Figure 4.
Only group summaries leave memory. Fig. 5 and S3 coordinates enter after fitting.
"""
import sys, csv, hashlib
from pathlib import Path
from io import BytesIO
from itertools import product
import pymupdf
from scipy.optimize import minimize_scalar
from read_panels import HERE,extract
from stress import extend
from check import table
from PIL import Image
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import linear_sum_assignment
def recover(source,num,n,dy=2,alpha=1):
    img=np.asarray(Image.open(BytesIO(source.extract_image(num)['image'])).convert('RGB')).astype(float)
    # The reference numbers 23 and 25 refer to C (fast) and B (slow).
    # Smooth only a horizontal segment entirely inside the axes and away from markers
    x0,x1=203.25,(348.4 if num==23 else 350.25)
    u,v=214,339
    z=255-img[:,u:v].mean(axis=2)
    z[:140]=z[466:]=0
    y,x=np.where(z>15)
    m=z[y,x]
    t=(x+u-x0)/(x1-x0)
    X=np.column_stack((1-t,t))
    result=[]
    cs=np.arange(140,467,dy)
    l,h=np.meshgrid(cs,cs)
    t=(np.arange(u,v)-x0)/(x1-x0)
    yy=(np.rint(l.ravel()[:,None]*(1-t)+h.ravel()[:,None]*t)).astype(np.int16)
    # Vote on candidate lines joining the two vertical axes. Fit each peak
    # to its supporting pixels, remove the inliers and search again.
    for k in range(n):
        sm=gaussian_filter1d(z,alpha,axis=0)
        ix=sm[yy,np.arange(v-u)].sum(axis=1).argmax()
        b=np.array([l.flat[ix],h.flat[ix]],float)
        for j in range(7):
            e=(y-X @ b)/np.hypot(1,(b[1]-b[0])/(x1-x0))
            w=np.sqrt(m*np.exp(-.5*(e/(1.2 if j<2 else .65))**2))
            b=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]
        result.append(b)
        near=np.abs(e)<1.55
        z[y[near],x[near]]=0
        m[near]=0
    yticks=[558.35,442.98,328.78,214.27,99.73] if num==23 else [565.33,448.75,332.4,216.4,99.7]
    q=np.polyfit(yticks,np.arange(5)*200,1)
    return np.polyval(q,np.array(result))

def span(q,e):
    # Each endpoint can err by +/- e ng/mL. Percent change increases with the
    # last value and decreases with the initial value. SD is convex, so its
    # maximum over the resulting box is achieved at a corner.
    a,b=q.T
    lo=100*((b-e)/(a+e)-1)
    hi=100*((b+e)/(a-e)-1)
    ends=np.array(list(product([False,True],repeat=len(a))))
    upper=np.std(np.where(ends,lo,hi),axis=1,ddof=1).max()
    # Minimize the joint sum of squares over the unknown common center
    # and all feasible values. At fixed center, project onto each interval.
    def objective(c):
        return np.sum((np.clip(c,lo,hi)-c)**2)/(len(a)-1)
    lower=minimize_scalar(objective,bounds=(lo.min(),hi.max()),method='bounded')
    assert lower.success
    return np.sqrt(lower.fun),upper

def run(folder,dest):
    with (HERE/'sources.tsv').open() as f:
        rec=next(r for r in csv.DictReader(f,delimiter='\t') if r['file']=='PMC13161591.pdf')
    raw=(Path(folder)/rec['file']).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==rec['sha256']
    with pymupdf.open(stream=raw,filetype='pdf') as pdf:
        assert {23,25}.issubset(i[0] for i in pdf[6].get_images())
        recovered={(num,step):recover(pdf,num,n,step) for num,n in [(23,9),(25,12)] for step in [2,3]}
    # Compare to the respiratory plots only now, using minimum total
    # squared discrepancy between sets of paired S1P coordinates.
    w=extend(extract(folder))
    rows=[];bounds=[]
    for (num,step),q in recovered.items():
        sign,name,target=(1,'fast',23.2) if num==23 else (-1,'slow',39.6)
        a,b,c,d,*_=w[w[:,-1]==sign].T
        points=np.column_stack([a,(b+c)/2])
        i,j=linear_sum_assignment(np.sum((q[:,None,:]-points[None,:,:])**2,axis=2))
        err=np.abs(q[i]-points[j])
        delta=100*(q[:,1]/q[:,0]-1)
        assert err.max()<1.5
        rows.append(dict(group=name,search_step_px=step,n=len(q),mean_percent=delta.mean(),sd_percent=delta.std(ddof=1),
            printed_sd=target,mean_change_ng_ml=(q[:,1]-q[:,0]).mean(),mean_abs_distance_ng_ml=err.mean(),
            max_abs_distance_ng_ml=err.max()))
        if step!=2:continue
        for e in [0,1,2,3,4,5,6,8,10]:
            low,high=span(q,e)
            bounds.append(dict(group=name,reading_error_ng_ml=e,sd_min=low,sd_max=high,
                feasible_printed_sd=(low<=target+.05 and high>=target-.05)))
    table(dest,'line_check',rows)
    table(dest,'line_errors',bounds)
    print('Finished the independent trajectory reading and comparison.')

if __name__=='__main__':
    assert __debug__
    run(sys.argv[1], Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results')
