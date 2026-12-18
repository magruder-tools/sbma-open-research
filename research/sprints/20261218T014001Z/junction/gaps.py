"""P61j. Combine rounded means and SDs with uncertain grouped quantiles.
No use of the doubtful medians. These are conditional algebraic constraints.
"""
from weight import *


def valid(dims,row,z):
    # Sufficient compatibility screen for continuous values in centered closed bins.
    (m,p)=dims
    radius=(m[1]-m[0])/2
    mu=float(row['mean'+str(z)])
    sd=float(row['sd'+str(z)])
    lo=m-radius;hi=m+radius
    if not p @ lo <= mu <= p @ hi:return (False,np.nan,np.nan)
    # Smallest variance via projection to a clipped common value at this mean.
    t=brentq(lambda v:p @ np.clip(v,lo,hi)-mu,lo.min(),hi.max(),xtol=1.e-15)
    mnv=p @ (np.clip(t,lo,hi)-mu)**2
    # Largest via endpoint mixtures. Allocate mean increments where lo+hi is highest.
    cap=p*(hi-lo)
    inc=np.clip(mu-p @ lo-(cap[::-1].cumsum()[::-1]-cap),0,cap)
    mxv=p @ (lo-mu)**2 + inc @ (lo+hi-2*mu)
    assert abs(p @ lo+sum(inc)-mu)<1.e-8
    return mnv <= sd**2*(573/574) and sd**2<=mxv,np.sqrt(mnv)/sd,np.sqrt(mxv)/sd


def qinterval(dims,row,z,eta,flip=False,openends=True):
    values,p=dims
    step=values[1]-values[0]
    a=values-step*.5
    b=values+step*.5
    if openends:a[0]=0.;b[-1]=np.inf
    if flip:a,b,p=-b[::-1],-a[::-1],p[::-1]
    c=np.r_[0,p.cumsum()]
    c[-1]=1.
    breaks=np.clip(np.r_[c+eta,c-eta],0,1)
    low,hi,smax=moments(row,z)
    ss=row['sd'+str(z)]
    smin=(float(ss)-err(ss))*np.sqrt(573/574)
    if flip:low,hi=-hi,-low
    def evaluate(q):
        l=np.r_[-np.inf,a][np.searchsorted(c,q-eta,side='left')]
        r=np.r_[b,np.inf][np.searchsorted(c,q+eta,side='right')-1]
        return np.minimum((l-hi)/smax,(l-hi)/smin),np.maximum((r-low)/smax,(r-low)/smin)
    return breaks,evaluate


def gap(area,stain):
    (a,x),(b,y)=area,stain
    cut=np.unique(np.r_[a,b,0,1])
    mass=np.diff(cut)
    good=mass>1e-14
    # Tiny intervals, if any, receive completely uninformative limits.
    q=(cut[1:]+cut[:-1])[good]/2
    xl,xu=x(q);yl,yu=y(q)
    l=np.r_[xl-yu,-np.inf];h=np.r_[xu-yl,np.inf]
    w=np.r_[mass[good],mass[~good].sum()]
    # Minimize mean squared standardized gap subject to a zero mean gap.
    # Use a dual bound at any multiplier, so root error cannot tighten the result.
    def avg(k):return w @ np.clip(k,l,h)
    k=0
    if avg(-100)<0<avg(100):k=brentq(avg,-100,100)
    v=np.clip(k,l,h)
    dual=w @ (v*v-2*k*v)
    return 1-dual*.5


def limits(xy,rows,z,slack):
    d=rows.iloc[1];r=rows.iloc[0]
    a=qinterval(xy[0],d,z,slack)
    ub,neg=[gap(a,qinterval(xy[1],r,z,slack,flip))for flip in [False,True]]
    # Only use nonnegative improvements. Flag infeasible standardized gaps separately.
    assert min(ub,neg)>=-1
    lower,upper,sy=moments(r,z)
    mean,_,sa=moments(d,z)
    return [lower-sy*sa*max(0,neg)/mean,upper+sy*sa*max(0,ub)/mean,ub,neg]


def check_gaps(folder,output):
    files(folder)
    im=original(folder)
    t=tables(folder)
    rows=[];diag=[]
    for j,(n,a)in enumerate(PAIR):
        labels=[MUSCLES[j//2],MODELS[j%2],n+a]
        b=t[(t.muscle==labels[0])&(t.model==labels[1])&(t.table==2)]
        assert list(b.measure)==['NADH','CSA']
        for th,h in SENS:
            xy=[(proportions(im,a,z,th,h),proportions(im,n,z,th,h))for z in range(2)]
            flags=[]
            for z in range(2):
                for i,s in enumerate((a,n)):
                    f,mx,my=valid(xy[z][i],b.iloc[1-i],z)
                    flags.append(f)
                    diag.append([s,z,th,h,f,mx,my])
            for sl in [0,.005,.01,.02,.03]:
                c,m=[limits(xy[z],b,z,sl)for z in range(2)]
                rows.append([*labels,th,h,all(flags),sl,m[0]-c[1],m[1]-c[0],*c[2:],*m[2:]])
    cols='muscle model panels threshold edge feasible slack lower upper rho_max_ctrl neg_max_ctrl rho_max_model neg_max_model'
    q=pd.DataFrame(rows,columns=cols.split())
    d=pd.DataFrame(diag,columns='panel arm threshold edge centered_ok min_sd_ratio max_sd_ratio'.split())
    output.mkdir(parents=True,exist_ok=True)
    q.to_csv(output/'gaps.csv',index=False,float_format='%.10g')
    d.to_csv(output/'compatibility.csv',index=False,float_format='%.10g')
    print(d.groupby('panel').centered_ok.sum())
    print(d.query('threshold==25 and edge==0 and not centered_ok'))
    print(q.query('threshold==25 and edge==0 and slack==0').round(7).to_string(index=False))
    print(q.groupby(['panels','slack']).agg({'lower':'min','upper':'max'}).round(8).to_string())


if __name__=='__main__':check_gaps(*map(Path,sys.argv[1:3]))
