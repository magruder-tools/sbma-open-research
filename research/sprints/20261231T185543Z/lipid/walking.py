"""Sensitivity of six-minute distance associations to the set of observations.
Reuses Figure 4 only as a common distribution of the two measured blood values.
"""
import sys, csv
from pathlib import Path
from itertools import product,combinations
import pymupdf
import numpy as np
from scipy.stats import pearsonr,t
from read_panels import HERE, image, circle_centers, X_TICKS
from lines import recover
from check import r,table,describe

def walk(im,j,thr=45):
    XW=[X_TICKS[0],X_TICKS[1],[207.46,283.44,359.11,435.15,510.9,586.65],[759.1,824.58,890.16,955.74,1021.7,1087,1152.9,1218.45]]
    YW=[[1677,1717.19,1758,1798.34,1839,1879.58,1920.09,1960.53,2001.35,2041.88],
    [1681.52,1721.47,1761.25,1801.28,1841.32,1881.06,1921,1960.87,2001,2040.62],
    [1806.45,1866.6,1927,1987.13,2047.79,2108.1,2168.5],[1807,1867.99,1929,1990.02,2051,2111.84,2172.53]]
    crop=[(162,616,1667,2060),(711,1160,1667,2060),(176,656,1770,2185),(750,1227,1770,2185)]
    xs=np.polyfit(XW[j],np.arange(len(XW[j]))*100+(-400 if j==3 else 200),1)
    ys=np.polyfit(YW[j],np.arange(len(YW[j]))*(-50)+(450 if j>=2 else 550),1)
    arr=[]
    for sign in [-1,1]:
        xy=circle_centers(im,j,sign,thr,crop[j])
        # Merge adjacent peaks within 10 pixels. A regression line splits one disk.
        diff=np.hypot(*np.diff(xy,axis=0).T)
        if diff.min()<10:
            k=diff.argmin()
            xy=np.concatenate((xy[:k],xy[k:k+2].mean(axis=0,keepdims=True),xy[k+2:]))
        x=np.polyval(xs,xy[:,0]);y=np.polyval(ys,xy[:,1])
        arr.extend(zip(x,y,np.full(len(y),sign)))
    return np.array(arr)

def load(folder):
    with (HERE/'sources.tsv').open() as f:
        src={r['file']:r for r in csv.DictReader(f,delimiter='\t')}
    names=['jcn-22-327-s003.pdf','PMC13161591.pdf']
    figs=[image(src[name],folder) for name in names]
    with pymupdf.open(Path(folder)/names[1]) as pdf:
        slow=recover(pdf,25,12)
        fast=recover(pdf,23,9)
    a,b=np.vstack([slow,fast]).T
    g=np.r_[np.repeat(-1,12),np.repeat(1,9)]
    return figs,a,b,g

# Printed correlations, Table 1 moments by visit and progression group.
R=[-.285,.080,.265,.462]
P=[.224,.738,.304,.062]
M=np.array([[[381.79,90.70],[231.39,141.04]],[[347.21,81.84],[148.33,151.79]]])
LABEL=['S3D_left','S3D_right','5D_left','5D_right']

def evidence(panels,out):
    rows=[]
    for j,p in enumerate(panels):
        corr,prob=pearsonr(*p[:,:2].T)
        assert abs(corr-R[j])<.004 and abs(prob-P[j])<.008
        for k,(s,n) in enumerate([(-1,12),(1,9)]):
            val=p[p[:,2]==s,1]
            m,sd=M[j//2,k]
            full=np.r_[val,np.zeros(n-len(val))]
            assert abs(full.mean()-m)<.5 and abs(full.std(ddof=1)-sd)<.5
            rows.append(dict(panel=LABEL[j],r_print=R[j],r_read=corr,p_print=P[j],p_read=prob,
                group='fast' if s>0 else 'slow',plotted_n=len(val),added_zeros=n-len(val),
                plotted_mean=val.mean(),table_mean=m,zero_inclusive_mean=full.mean(),
                table_sd=sd,zero_inclusive_sd=full.std(ddof=1)))
    table(out,'walk_checks',rows)

def sets(panels,inputs,g,j):
    """Use only horizontal marginals. Both panels must refer to the same subset.
    Sorting is optimal for one-dimensional bottleneck distance.
    """
    p=panels[j]
    slow=np.flatnonzero(g<0)
    assert (p[:,2]<0).sum()==len(slow)
    for sub in combinations(np.flatnonzero(g>0),int((p[:,2]>0).sum())):
        ids=np.r_[slow,sub]
        errors=[]
        for k in [j,j+1]:
            errs=[]
            for sign in [-1,1]:
                sample=np.sort(inputs[k][ids[g[ids]==sign]])
                vals=np.sort(panels[k][panels[k][:,2]==sign,0])
                errs.append(np.max(abs(sample-vals)))
            errors.append(max(errs))
        yield ids,np.array(errors)

def moments(visit,n,rounding):
    # Sum and sum of squares for the n positive distances, identical to those
    # in the entire sample if the others all have a zero.
    low=M[visit]-rounding
    high=M[visit]+rounding
    sizes=np.array([12,9])
    def stats(z):
        return sizes @ z[:,0],((sizes-1) @ (z[:,1]**2)+sizes @ (z[:,0]**2))
    sumlo,sqlo=stats(low)
    sumhi,sqhi=stats(high)
    return np.array([sumlo/n,sumhi/n]),np.sqrt(np.array([sqlo-sumhi**2/n,sqhi-sumlo**2/n])/(n-1))

def expand(j,z,sub,err,rounding):
    """Unnormalized full centered cross-product via a zero group correction."""
    n=len(sub); m=21-n
    rest=np.setdiff1d(np.arange(21),sub)
    mu,sy=moments(j//2,n,rounding)
    diff=z[sub].mean()-z[rest].mean()+np.array([-2,2])*err
    sx=z[sub].std(ddof=1)+np.array([-1,1])*np.sqrt(n/(n-1))*err
    rr=R[j]+np.array([-.1,.1])*rounding
    within=[(n-1)*x*y*w for x,y,w in product(sx,sy,rr)]
    between=[(n*m/21)*x*y for x,y in product(diff,mu)]
    return np.array([min(within)+min(between),max(within)+max(between)])

def walk_sd(panels):
    # Rearrangement inequality within the two groups, using left panel y margins.
    values=[]
    for sign,n in [(-1,12),(1,9)]:
        def get(p):
            y=p[p[:,2]==sign,1]
            return np.sort(np.r_[y,np.zeros(n-len(y))])
        values.append([get(panels[j]) for j in (0,2)])
    return np.array([np.std(np.concatenate([y-x[::order] for x,y in values]),ddof=1) for order in [1,-1]])

def independent(panels,a,b,g,out):
    # No allocation of a walk distance to any particular line is needed here.
    d=b-a
    inputs=[a,b,b,d]
    choices=[list(sets(panels,inputs,g,j)) for j in (0,2)]
    rows=[]
    centered=walk_sd(panels)
    for e,ey,rounding in [(0,0,0),(1,1,.005),(2,2,.005),(3,3,.005),(5,3,.005)]:
        # Horizontal dot-to-line tolerance fixed at 5 ng/mL plus line errors,
        # including two endpoint errors for a change.
        legal=[[idx for idx,ds in arr if np.all(ds<=np.array([5+e,5+e*(1+k)]))] for k,arr in enumerate(choices)]
        assert [len(z) for z in legal]==[1,1]
        A,B,C,D=[expand(j,s,legal[j//2][0],e*(1+(j==3)),rounding) for j,s in enumerate(inputs)]
        denw=centered+np.array([-1,1])*np.sqrt(21/20)*2*ey
        assert denw.min()>0
        for label,cross,u,tol in [('dS_dWalk',D-B[::-1]+A,d,2*e),('S0_dWalk',C-D[::-1]-A[::-1],a,e)]:
            dens=u.std(ddof=1)+np.array([-1,1])*np.sqrt(21/20)*tol
            bounds=[q/(20*sw*su) for q,sw,su in product(cross,denw,dens)]
            rows.append(dict(contrast=label,endpoint_error_ng_ml=e,walk_error_m=ey,table_rounding=rounding,
                baseline_subsets=len(legal[0]),final_subsets=len(legal[1]),cov_min=cross[0]/20,cov_max=cross[1]/20,
                sd_walk_change_min=denw[0],sd_walk_change_max=denw[1],outer_min=max(-1.,min(bounds)),outer_max=min(1.,max(bounds))))
    table(out,'walk_bounds',rows)

def distances(pair,covs,g,tol=5,ydiff=6):
    """Full enumeration. In a visit, one dot from each panel per selected line."""
    p,q=pair
    a,b=covs
    tol1,tol2=np.broadcast_to(tol,(2,))
    options=[]
    for x,y,s in p:
        choices=[]
        for k in np.flatnonzero((g==s)&(abs(a-x)<=tol1)):
            for j in np.flatnonzero((q[:,2]==s)&(abs(q[:,0]-b[k])<=tol2)&(abs(q[:,1]-y)<=ydiff)):
                choices.append((k,j))
        options.append(choices)
    order=sorted(range(len(p)),key=lambda i:len(options[i]))
    walked=np.zeros(len(g))
    def rec(i,used,seen):
        if i==len(order):
            yield walked.copy()
            return
        z=order[i]
        for k,j in options[z]:
            if k in used or j in seen:continue
            walked[k]=(p[z,1]+q[j,1])/2
            yield from rec(i+1,used|{k},seen|{j})
            walked[k]=0.
    yield from rec(0,set(),set())

def model(u,g,x,keep,baseline=None):
    covs=[] if baseline is None else [baseline]
    X=np.column_stack([np.ones(len(g)),g>0,x,*covs])[keep]
    v=u[keep]
    beta=np.linalg.lstsq(X,v,rcond=None)[0]
    df=len(v)-len(beta)
    se=np.sqrt(np.linalg.inv(X.T @ X)[1,1]*np.sum((v-X @ beta)**2)/df)
    hw=t.ppf(.975,df)*se
    return dict(n=len(v),starting_S1P=baseline is not None,fast_minus_slow=beta[1],low=beta[1]-hw,high=beta[1]+hw)

def angle(u,v,du,dv):
    # r is the cosine of the angle between centered vectors. Each vector
    # can rotate at most arcsin(radius/norm) under additive errors.
    def radius(z,e):
        ratio=np.sqrt(len(z))*e/np.linalg.norm(z-z.mean())
        assert ratio<1
        return np.arcsin(ratio)
    theta=np.arccos(r(u,v))
    shift=radius(u,du)+radius(v,dv)
    return np.cos(min(np.pi,theta+shift)),np.cos(max(0,theta-shift))

def joint(panels,a,b,g,out):
    rows=[]
    d=b-a
    for e in [0,1,2,3,5,8,10]:
        # Plot x tolerance 5, plot y tolerance 3. For dS, the line adds two errors.
        xs=list(distances(panels[:2],[a,b],g,5+e))
        ys=list(distances(panels[2:],[b,d],g,[5+e,5+2*e]))
        assert len(xs) and len(ys)
        for key,u,du in [('dS_dWalk',d,2*e),('S0_dWalk',a,e)]:
            bounds=[angle(u,y-x,du,6) for x,y in product(xs,ys)]
            rows.append(dict(contrast=key,endpoint_error_ng_ml=e,each_walk_error_m=3,
                baseline_layouts=len(xs),final_layouts=len(ys),outer_min=min(l for l,h in bounds),
                outer_max=max(h for l,h in bounds)))
    table(out,'walk_joint',rows)

def direct(panels,a,b,g,out):
    d=b-a
    xs=list(distances(panels[:2],[a,b],g))
    ys=list(distances(panels[2:],[b,d],g))
    print('Walking layouts',len(xs),len(ys))
    assert len(xs)==len(ys)==1
    x,y=xs[0],ys[0]
    rows=[]
    for name,keep in [('all_zero_inclusive',np.ones(len(g),bool)),('initial_positive',x>0),('both_positive',(x>0)&(y>0))]:
        for label,u,v in [('dS_final_walk',d,y),('dS_initial_walk',d,x),('dS_dWalk',d,y-x),('S0_dWalk',a,y-x)]:
            rows.append(describe(label+'_'+name,u[keep],v[keep]))
    rows.append(describe('dS_final_walk_given_initial_walk_S0_all',d,y,x,a))
    rows.append(describe('dS_dWalk_given_group_all',d,y-x,g))
    table(out,'walk_associations',rows)
    fit=[]
    for label,keep in [('zero_inclusive',np.ones(len(g),bool)),('initial_positive',x>0),('both_positive',(x>0)&(y>0))]:
        for extra in (None,a):
            fit.append(dict(walkers=label,**model(b,g,x,keep,extra)))
    table(out,'walk_adjustment',fit)

if __name__=='__main__':
    assert __debug__
    figs,a,b,g=load(sys.argv[1])
    dest=Path(sys.argv[2]) if len(sys.argv)>2 else HERE/'results'
    panels=[walk(figs[j//2],j) for j in range(4)]
    evidence(panels,dest)
    independent(panels,a,b,g,dest)
    direct(panels,a,b,g,dest)
    joint(panels,a,b,g,dest)
