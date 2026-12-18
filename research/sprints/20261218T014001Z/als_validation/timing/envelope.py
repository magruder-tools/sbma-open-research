"""P54g. Relaxed bounds for the simple within-purple-sample correlation.
Only aggregate results are reported. See proof in README.
"""
from geometry import *
import pandas as pd


def boxes(a,D,cut,unrestricted=False,rev=False):
    # Require the off-grid cluster to be the only non-UKB mark.
    x,y=axis(a)
    r,g,b=a.transpose(2,0,1)
    x0,dx,y0,dy=calibration(a)
    R=D/2
    def colors(c):
        return (b-r>=c)&(b-g>=c)&(r<215)&(np.abs(r-g)<14)&(x<-1.43)&(x>-15)&(y>0)&(y<101)
    q=colors(cut)
    broad=colors(12)
    off=q&(np.abs(x-x.round())*dx>R+.7)
    assert off.any() and np.all(y[off]>80)
    # Generous pixel centering errors. The extreme pixels localize one off-grid mark.
    a1=(x[off].max()-(R+.5)/dx,x[off].min()+(R+.5)/dx,
          y[off].max()-(R+.5)/dy,y[off].min()+(R+.5)/dy)
    assert a1[0]<a1[1]<-7 and a1[2]<a1[3] and a1[2]-R/dy>75
    mandatory=[]
    support=[]
    for j in range(-14,-1):
        # Every witness needs one mark in a vertical range. Greedy selection makes
        # these marks distinct even when the graph contains overlapping circles.
        cond=q&(np.abs(x-j)*dx<=4)&~((y>75)&(j in [-8,-7]))
        iy=np.unique(np.where(cond)[0])
        assert len(iy)>0
        prev=None
        for z in iy[::(-1 if rev else 1)]:
            if prev is None or abs(z-prev)>D:
                t=(y0-z)/dy
                mandatory.append((j,j,t-R/dy,t+R/dy))
                prev=z
        # Any extra integer-year mark must leave a colored pixel close to its center.
        u=np.unique(np.where(broad&(np.abs(x-j)*dx<=R+.7))[0])
        for rows in np.split(u,np.where(np.diff(u)>D+1)[0]+1):
            support.append((j,j,(y0-rows.max()-R-.5)/dy,(y0-rows.min()+R+.5)/dy))
    if unrestricted:support=[(k,k,-5,119) for k in range(-14,-1)]
    return np.array(mandatory),np.array([a1]),np.array(support)


def rectangle(u1,u2,v1,v2,t,q):
    # Max of 2uv - q*(t*u^2+v^2/t) over a box. Interior saddle for q<1.
    def h(u,v):return 2*u*v-q*(t*u*u+v*v/t)
    return np.maximum.reduce([h(u,np.clip(u*t/q,v1,v2))for u in (u1,u2)]+
                           [h(np.clip(v/(t*q),u1,u2),v)for v in (v1,v2)])


def extremes(M,F,E):
    n=A-1-len(M)
    limits={}
    for j in [0,2]:
        limits[j]=((M[:,j].sum()+F[0,j]+n*E[:,j].min())/A,
                   (M[:,j+1].sum()+F[0,j+1]+n*E[:,j+1].max())/A)
    return limits


def upper(marks,r2,sign=1,muh=-6.4,delta=.05,dual=True,spacing=.5,ratio=1.1):
    M,F,E=marks
    K=A-1-len(M)
    assert K>=1
    limits=extremes(M,F,E)
    if muh is None:
        muh=sum(limits[0])*.5
        delta=(limits[0][1]-limits[0][0])/2
    # Range for ratio of centered vector norms. At least two x values differ by
    # 12 and two y values differ by >60. Even the full y-axis spans only 124.
    assert M[:,2].max()-M[:,3].min()>60 and np.ptp(M[:,0])==12
    assert min(M[:,2].min(),F[:,2].min(),E[:,2].min())>=-5
    assert max(M[:,3].max(),F[:,3].max(),E[:,3].max())<=119
    ts=np.exp(np.arange(np.log(.4),np.log(82)+np.log(ratio),np.log(ratio)))
    C=np.arange(limits[2][0],limits[2][1]+spacing,spacing)
    t,c=np.meshgrid(ts,C)
    t,c=t.reshape(-1,1),c.reshape(-1,1)
    h=spacing/2
    q=np.sqrt(r2)/np.cosh(.5*np.log(ratio))
    def integer(B):
        u=sign*(B[:,0]-muh)
        v=np.clip(u*t/q,B[:,2]-c,B[:,3]-c)
        return 2*u*v-q*(t*u**2+v**2/t)
    allm=integer(M).sum(axis=1)
    xl,xh=sorted(sign*(F[0,:2]-muh))
    frac=rectangle(xl,xh,F[0,2]-c,F[0,3]-c,t,q).ravel()
    other=integer(E)
    ex=sign*(E[:,0]-muh)
    xsum=sign*(M[:,0]-muh).sum()
    # For any multiplier L, each option can add L times its x deviation.
    # Compensate the prescribed mean tolerance and all mandatory x contributions.
    def over(L):
        f=other+L[:,None]*ex
        i=f.argmax(axis=1)
        u=f[np.arange(len(i)),i]
        v=np.where(L>=0,xh,xl)
        return (K*u+L*(xsum+v)+A*delta*abs(L),
                K*ex[i]+xsum+v+A*delta*np.sign(L))
    zero=np.zeros(len(t))
    extra=over(zero)[0]
    if dual:
        left,right=zero-300,zero+300
        for _ in range(15):
            mid=(left+right)/2
            val,sub=over(mid)
            extra=np.minimum(extra,val)
            left=np.where(sub<0,mid,left)
            right=np.where(sub>=0,mid,right)
    val=allm+frac+extra+A*(2*delta*h+q*(t.ravel()*delta**2+h*h/t.ravel()))
    return val.max()


def grid_free(m,r2,sign,d=.2):
    # Enclose every feasible year mean, with no need for the printed 6.4.
    lo,hi=extremes(*m)[0]
    scores=[upper(m,r2,sign,muh=c,delta=d,spacing=1.,ratio=1.18)
            for c in np.arange(lo+d,hi+d,2*d)]
    return max(scores)


if __name__=='__main__':
    n,out=sys.argv[1:]
    a=read(n)
    rows=[]
    for D in [16,20]:
        for relaxed in [False,True]:
            m=boxes(a,D,32,relaxed)
            for r2 in [.55,.60,.65,.68,.7389,.74]:
                for sign in [1,-1]:
                    for key,w in [('reported_mean',upper(m,r2,sign)),
                          ('single_wide_cell',upper(m,r2,sign,muh=None)),
                          ('free_mean',grid_free(m,r2,sign))]:
                        rows.append(dict(D=D,all_hidden_scores_in_axis=relaxed,mandatory_integer=len(m[0]),
                                 sign=sign,mean_mode=key,test_r2=r2,upper=w,excluded=w<0))
    df=pd.DataFrame(rows)
    print(df.groupby(['D','all_hidden_scores_in_axis','mean_mode','test_r2']).upper.max().unstack().round(2))
    df.to_csv(Path(out)/'envelope.csv',index=False,float_format="%.8g")
