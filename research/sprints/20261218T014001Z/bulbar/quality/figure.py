"""W14j. Estimate points from the two embedded graphs, respecting the separate axes."""
from study import *
import pymupdf
from scipy.stats import t
from scipy.optimize import minimize_scalar
def centers(binary):
    i=np.flatnonzero(binary)
    return np.array([(j[0]+j[-1])/2 for j in np.split(i,np.flatnonzero(np.diff(i)>1)+1) if len(j)])
def chart():
    pdf=source()
    blocks=pdf[23].get_images()
    assert [b[0] for b in blocks][:2]==[61,63]
    values={}
    # The PDF page has 90 degree rotation. Native increasing x goes down in the rendered graph.
    for j,(rgb,alpha) in enumerate([(63,62),(61,60)]): # PCS, MCS
        a=pymupdf.Pixmap(pdf,alpha);r=pymupdf.Pixmap(pdf,rgb)
        x=np.frombuffer(a.samples,dtype='uint8').reshape(a.height,a.width)
        z=np.frombuffer(r.samples,dtype='uint8').reshape(r.height,r.width,3).astype(int)
        ticks=centers(x[400]>10)
        levels=np.r_[np.arange(22,0,-4),0,np.arange(-2,-23,-4)]
        slope,inter=np.polyfit(levels,ticks,1)
        assert max(abs(inter+slope*levels-ticks))<1.2
        for arm,col in enumerate([2,0]): # placebo blue, active red
            mask=((z[:,:,col]-z[:,:,1]>40)&(x>30))
            for v,(u,l) in [(24,(138,170)),(12,(257,302))]:
                left,middle,right=centers(mask[u:l].sum(axis=0)>=9)
                bound=(left+right)/2
                assert abs(bound-middle)<5.
                # Error-bar midpoint and half width as main readouts. Marker center as sensitivity.
                values[j,v,arm]=((bound-inter)/slope,(right-left)/(-2*slope),(middle-inter)/slope,slope,inter)
    return values
def compare(a0,s0,n0,a1,s1,n1):
    var=s0*s0/n0+s1*s1/n1
    df=var**2/((s0*s0/n0)**2/(n0-1)+(s1*s1/n1)**2/(n1-1))
    sp=sqrt(((n0-1)*s0**2+(n1-1)*s1**2)/(n0+n1-2)*(1/n0+1/n1))
    return var**.5,df,2*t.sf(abs(a1-a0)/sqrt(var),df),2*t.sf(abs(a1-a0)/sp,n0+n1-2),\
           (a1-a0)-t.ppf(.975,n0+n1-2)*sp,(a1-a0)+t.ppf(.975,n0+n1-2)*sp
def stats(z):
    for j,tag in enumerate(('PCS','MCS')):
        for v,ns in [(24,(22,21)),(12,(22,20))]:
            for data in ['published_points','graph_SE_mid','graph_markers']:
                rows=[]
                for i,n in enumerate(ns):
                    if data.startswith('graph'):
                        r,s,m,_,_=z[j,v,i]
                        rows.append((r if data.endswith('mid') else m,s*sqrt(n),n))
                    else:rows.append((*(diff if v==24 else diff12)[i][j],n))
                se,df,wp,ep,lo,hi=compare(*rows[0],*rows[1])
                yield dict(component=tag,v=v,data=data,placebo=rows[0][0],active=rows[1][0],
                         contrast=rows[1][0]-rows[0][0],se=se,df=df,welch_p=wp,pooled_p=ep,
                         pooled_low=lo,pooled_high=hi)
def corr_bound(N,n,B,S,D,R,E,prec):
    # R, E and prec in percentage points. Conservatively move B, D, S by .055
    # when prec > 0. Test only the active arm, positive R and D.
    t=.055 if prec>0 else 0
    b=B-t;s=S+t;d=D+t;r=(R-prec)/100;ser=(E+prec)/100
    T=(N-1)*s*s
    H=N*n/(N-n)
    assert r>0 and (b-sqrt(T/H))*r>d
    # All denominators positive. Optimize subset mean b+x. Interior analytic solution.
    u=-r*T/(H*(b*r-d))
    assert abs(u)<sqrt(T/H)
    def obj(x):
        return sqrt(n/(n-1))*((b+x)*r-d)/(ser*sqrt(T-H*x*x))
    sol=minimize_scalar(obj,bounds=(-sqrt(T/H),sqrt(T/H)),method='bounded')
    exact=sqrt(n/(n-1))*sqrt((b*r-d)**2/T-r*r/H)/ser
    assert abs(exact-sol.fun)<1e-6 and abs(exact-obj(u))<1e-6
    return b-sqrt(T/H),n/(n-1)*(d-(b-sqrt(T/H))*r),-exact
def sensitivity(z):
    for v,ns in [(24,[21,20,19]),(12,[20,19,18])]:
        for n,prec in product(ns,[0,.25,.5,1.]):
            try:
                r,e=z[0,v,1][:2]
                out=corr_bound(24,n,*base[1][0],(diff if v==24 else diff12)[1][0][0],r,e,prec)
            except AssertionError:
                # If zero covariance is feasible under this inequality the test is uninformative.
                if (base[1][0][0]-.055-sqrt(23*(12.8+.055)**2*(24-n)/(24*n)))*(r-prec)/100>(diff if v==24 else diff12)[1][0][0]+.055:raise
                out=('','','')
            yield dict(month=v,paired=n,plot_tolerance=prec,min_possible_baseline=out[0],
                       maximum_sample_covariance=out[1],maximum_correlation=out[2])
if __name__=='__main__':
    z=chart()
    save('chart',[dict(component=['PCS','MCS'][j],month=v,arm=['placebo','active'][i],percent=h,
                      SE=e,marker=m,pixels_per_point=s,origin=inter)
                  for (j,v,i),(h,e,m,s,inter) in z.items()])
    save('tests',stats(z))
    save('association',sensitivity(z))
